#!/usr/bin/env python3
"""T-1927 verifier.  Rebuilds every instance from the curve file and the published target rule,
re-certifies the curves, checks every recovered scalar, then recomputes the whole analysis:
one-way ICC of cost by curve with a cluster bootstrap, the between/within variance split with a
permutation test, the split-half correlation on disjoint target halves, and the smallest
per-curve effect the design can exclude.  Stdlib only, deterministic.
"""
import base64, hashlib, json, math, os, random, sys, zlib

HERE = os.path.dirname(os.path.abspath(__file__))
M64 = (1 << 64) - 1

def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & M64
    z = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def ec_add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if P == Q: l = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
    else:      l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)

def ec_mul(k, P, p):
    R = None
    while k:
        if k & 1: R = ec_add(R, P, p)
        P = ec_add(P, P, p); k >>= 1
    return R

BITS, NCURVE, NTGT = 40, 10, 150
A, J, CAPM, ESCW, C0 = 6, 256, 8, 4, 3200
FIELDS = 'solved k adds dps entries useless escapes capped restarts degen'.split()
HEAD = 'arm emode i curve tgt ok DB seed jseed maxadds'.split()
NHEAD = len(HEAD)

# ---------- instances, rebuilt and re-certified ----------
curves = json.load(open(os.path.join(HERE, 'curves40.json')))[:NCURVE]
cert_err = 0
inst = []
for ci, c in enumerate(curves):
    p, b, r, beta, lam = c['p'], c['b'], c['r'], c['beta'], c['lam']
    P = tuple(c['P'])
    try:
        assert is_prime(p) and p.bit_length() == BITS
        assert is_prime(r) and r * r > 16 * p and b % p != 0
        assert (P[1] * P[1] - P[0] ** 3 - b) % p == 0
        assert ec_mul(r, P, p) is None
        assert pow(beta, 3, p) == 1 and beta % p != 1
        assert (lam * lam + lam + 1) % r == 0
        assert ((beta * P[0]) % p, P[1]) == ec_mul(lam, P, p)
    except AssertionError:
        cert_err += 1
    for k in range(NTGT):
        n = 1 + splitmix64(BITS * 1000003 + ci * 7919 + k * 131071) % (r - 1)
        Q = ec_mul(n, P, p)
        inst.append({'curve': ci, 'tgt': k, 'p': p, 'b': b, 'r': r, 'n': n,
                     'Qx': Q[0], 'Qy': Q[1]})

# ---------- rows ----------
def read_rows():
    blob = os.path.join(HERE, 'data.json')
    if os.path.exists(blob):
        d = json.load(open(blob))
        cols = json.loads(zlib.decompress(base64.b64decode(d['b64'])).decode())
        names = d['columns']; nrow = len(cols[0])
        rows = []
        for t in range(nrow):
            rec = {names[k]: cols[k][t] for k in range(len(names))}
            rows.append(rec)
        src = 'data.json'
    else:
        rows = []
        for line in open(os.path.join(HERE, 'runs.tsv')):
            t = line.rstrip('\n').split('\t')
            if len(t) != NHEAD + len(FIELDS) + 30: continue
            rec = {'arm': t[0]}
            for k, nm in enumerate(HEAD[1:], start=1): rec[nm] = int(t[k])
            for k, nm in enumerate(FIELDS): rec[nm] = int(t[NHEAD + k])
            rows.append(rec)
        src = 'runs.tsv'
    # rebuild derivable columns and check them
    bad = 0
    for rec in rows:
        d = inst[rec['i']]
        DB = round(math.log2(math.sqrt(d['r'] / 6) / C0))
        seed = (rec['i'] * 1000003 + BITS * 61) & 0xFFFFFFFF
        jseed = seed if rec['arm'] == 'ind' else ((d['curve'] * 2654435761) & 0xFFFFFFFF)
        maxadds = 30 * math.isqrt(d['r'] // 6)
        if (rec.get('DB', DB) != DB or rec.get('seed', seed) != seed
            or rec.get('jseed', jseed) != jseed or rec.get('maxadds', maxadds) != maxadds
            or rec['curve'] != d['curve'] or rec['tgt'] != d['tgt']): bad += 1
        rec['DB'], rec['seed'], rec['jseed'], rec['maxadds'] = DB, seed, jseed, maxadds
        rec['r'] = d['r']
    return rows, src, bad

rows, src, param_bad = read_rows()
seen, dedup, dup_bad = {}, [], 0
for rec in rows:
    key = (rec['arm'], rec['emode'], rec['i'])
    if key in seen:
        if seen[key]['adds'] != rec['adds']: dup_bad += 1
        continue
    seen[key] = rec; dedup.append(rec)
rows = dedup

scal_bad = sum(1 for rec in rows if rec['solved'] != 1 or rec['k'] != inst[rec['i']]['n'])
censored = sum(1 for rec in rows if rec['solved'] != 1)
# recompute Q for a sample of rows straight from n, as an end-to-end check of the target rule
spot = 0
for rec in rows[::997]:
    d = inst[rec['i']]
    if ec_mul(d['n'], tuple(curves[d['curve']]['P']), d['p']) != (d['Qx'], d['Qy']): spot += 1

IDEAL = math.sqrt(math.pi / 12) * math.sqrt(6)
def cost(rec): return rec['adds'] / math.sqrt(rec['r'] / 6) / IDEAL

# ---------- statistics ----------
def icc_and_split(vals_by_curve):
    """one-way ICC, F, and the variance split"""
    allv = [v for g in vals_by_curve.values() for v in g]
    gm = sum(allv) / len(allv)
    within = sum((v - sum(g) / len(g)) ** 2 for g in vals_by_curve.values() for v in g)
    between = sum(len(g) * (sum(g) / len(g) - gm) ** 2 for g in vals_by_curve.values())
    dfb, dfw = len(vals_by_curve) - 1, len(allv) - len(vals_by_curve)
    msb, msw = between / dfb, within / dfw
    nbar = len(allv) / len(vals_by_curve)
    icc = (msb - msw) / (msb + (nbar - 1) * msw)
    return icc, msb / msw, between / (between + within)

def perm_F(vals_by_curve, reps=1200, seed=11):
    obs = icc_and_split(vals_by_curve)[1]
    flat = [v for g in vals_by_curve.values() for v in g]
    sizes = [len(g) for g in vals_by_curve.values()]
    rng = random.Random(seed); ge = 0
    for _ in range(reps):
        rng.shuffle(flat)
        g, o = {}, 0
        for k, s in enumerate(sizes):
            g[k] = flat[o:o + s]; o += s
        if icc_and_split(g)[1] >= obs: ge += 1
    return (ge + 1) / (reps + 1)

def boot_icc(vals_by_curve, reps=1200, seed=13):
    rng = random.Random(seed); keys = list(vals_by_curve); out = []
    for _ in range(reps):
        g = {}
        for t in range(len(keys)):
            k = keys[rng.randrange(len(keys))]
            src_ = vals_by_curve[k]
            g[t] = [src_[rng.randrange(len(src_))] for _ in range(len(src_))]
        try: out.append(icc_and_split(g)[0])
        except ZeroDivisionError: pass
    out.sort()
    return out[int(0.025 * len(out))], out[int(0.975 * len(out))]

def spearman(xs, ys):
    def rank(v):
        o = sorted(range(len(v)), key=lambda j: v[j]); r_ = [0.0] * len(v)
        for pos, j in enumerate(o): r_[j] = pos
        return r_
    rx, ry = rank(xs), rank(ys); n = len(xs)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx)); dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    return num / (dx * dy) if dx and dy else 0.0

def perm_rho(xs, ys, reps=20000, seed=17):
    obs = spearman(xs, ys); rng = random.Random(seed); ge = 0; yy = list(ys)
    for _ in range(reps):
        rng.shuffle(yy)
        if spearman(xs, yy) >= obs: ge += 1
    return obs, (ge + 1) / (reps + 1)


def spread_of_means(byc):
    ms = sorted(sum(g) / len(g) for g in byc.values())
    return ms[-1] / ms[0]

def subsample_spread(byc, k, reps=300, seed=23):
    """max/min of the curve means when only k targets per curve are kept.  If the whole
    per-curve spread is sampling noise, this reproduces the spread seen in designs with k
    targets, using nothing but this data set."""
    rng = random.Random(seed); out = []
    for _ in range(reps):
        g = {c: rng.sample(v, k) for c, v in byc.items()}
        out.append(spread_of_means(g))
    out.sort()
    return (out[len(out) // 2], out[int(0.025 * len(out))], out[int(0.975 * len(out))])

# expected range of n iid standard normals (Harter's exact values)
ERANGE = {10: 3.0775}
def predicted_spread(cv, nper, ncurve=10):
    """spread of curve means expected under pure sampling noise: the curve means scatter with
    sd = cv/sqrt(nper) about 1, and the range of ncurve of them is ERANGE sd wide."""
    sd = cv / math.sqrt(nper)
    half = ERANGE[ncurve] * sd / 2
    return (1 + half) / (1 - half)

report = {}
for arm in ('ind', 'shr'):
    for emode, nm in ((2, 'index+1'), (1, 'random')):
        sel = [rec for rec in rows if rec['arm'] == arm and rec['emode'] == emode]
        if not sel: continue
        byc = {}
        for rec in sel: byc.setdefault(rec['curve'], []).append(cost(rec))
        icc, F, share = icc_and_split(byc)
        lo, hi = boot_icc(byc)
        pF = perm_F(byc)
        ha, hb = {}, {}
        for rec in sel:
            (ha if rec['tgt'] % 2 == 0 else hb).setdefault(rec['curve'], []).append(cost(rec))
        cs = sorted(set(ha) & set(hb))
        rho, prho = perm_rho([sum(ha[c]) / len(ha[c]) for c in cs],
                             [sum(hb[c]) / len(hb[c]) for c in cs])
        means = sorted((sum(g) / len(g), c) for c, g in byc.items())
        allv = [v for g in byc.values() for v in g]
        mu = sum(allv) / len(allv)
        sd = math.sqrt(sum((v - mu) ** 2 for v in allv) / (len(allv) - 1))
        cv = sd / mu
        nper = len(allv) / len(byc)
        mde = 1 + 3 * cv * math.sqrt(2 / nper)
        report['%s_%s' % (arm, nm)] = {
            'runs': len(sel), 'curves': len(byc), 'per_curve': round(nper, 1),
            'mean_cost': round(mu, 4), 'cv': round(cv, 4),
            'icc': round(icc, 4), 'icc_ci': [round(lo, 4), round(hi, 4)],
            'F': round(F, 3), 'perm_p_F': round(pF, 4),
            'between_share': round(share, 4),
            'splithalf_rho': round(rho, 3), 'perm_p_rho': round(prho, 4),
            'curve_mean_min': round(means[0][0], 4), 'curve_mean_max': round(means[-1][0], 4),
            'spread_max_over_min': round(means[-1][0] / means[0][0], 4),
            'min_detectable_ratio_3se': round(mde, 4),
            'spread_predicted_noise': round(predicted_spread(cv, nper), 4),
            'spread_at_11_targets': [round(v, 4) for v in subsample_spread(byc, 11)],
            'spread_at_11_predicted': round(predicted_spread(cv, 11), 4),
            'icc_ci_upper_as_group_sd': round(math.sqrt(max(hi, 0.0)) * cv, 4),
        }

headline = {
  'rows_total': len(rows), 'source': src,
  'curves_certified': NCURVE - cert_err, 'cert_errors': cert_err,
  'instances': len(inst), 'scalar_mismatches': scal_bad, 'censored': censored,
  'param_mismatches': param_bad, 'duplicate_rows_that_disagreed': dup_bad,
  'target_rule_spotchecks_failed': spot,
  'icc_ind_det': report['ind_index+1']['icc'],
  'icc_ind_det_ci': report['ind_index+1']['icc_ci'],
  'icc_shr_det': report['shr_index+1']['icc'],
  'icc_shr_det_ci': report['shr_index+1']['icc_ci'],
  'icc_ind_rand': report['ind_random']['icc'],
  'icc_shr_rand': report['shr_random']['icc'],
  'min_detectable_ratio_3se': report['ind_index+1']['min_detectable_ratio_3se'],
  'any_icc_ci_excludes_zero': any(v['icc_ci'][0] > 0 for v in report.values()),
  'icc_ci_upper_max': max(v['icc_ci'][1] for v in report.values()),
  'spread_measured_det': report['ind_index+1']['spread_max_over_min'],
  'spread_predicted_det': report['ind_index+1']['spread_predicted_noise'],
  'spread_at_11_measured_det': report['ind_index+1']['spread_at_11_targets'][0],
  'spread_at_11_predicted_det': report['ind_index+1']['spread_at_11_predicted'],
  'escape_ratio_rand_over_det_ind': round(report['ind_random']['mean_cost'] / report['ind_index+1']['mean_cost'], 4),
}
print(json.dumps(report, indent=1, sort_keys=True))
print()
print('ECDLP_RESULT_JSON: ' + json.dumps(headline, sort_keys=True))

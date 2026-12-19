#!/usr/bin/env python3
"""T-1940 verifier.  Rebuilds and re-certifies the curves, rebuilds every target from the
published rule, checks every recovered scalar, then tests the shape of additions-to-solve in
each cell against a pure Rayleigh and against a Rayleigh shifted by an additive constant.

Both fits are closed-form method-of-moments, so the verifier is deterministic and needs no
optimizer: for T = d + s*Rayleigh(1), mean = d + s*sqrt(pi/2) and var = s^2*(2 - pi/2).
The KS null is bootstrapped because the parameters are fitted, which makes the plain
Kolmogorov critical value anticonservative.
"""
import base64, json, math, os, random, zlib

HERE = os.path.dirname(os.path.abspath(__file__))
M64 = (1 << 64) - 1
SQ_PI2 = math.sqrt(math.pi / 2)
SD_UNIT = math.sqrt(2 - math.pi / 2)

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
A, J, CAPM, ESCW, W = 6, 256, 8, 4, 16
DBS = (7, 10, 12, 14)
FIELDS = 'solved k adds dps entries useless escapes capped restarts degen'.split()
HEAD = 'DB emode i curve tgt ok seed maxadds'.split()

curves = json.load(open(os.path.join(HERE, 'curves40.json')))[:NCURVE]
cert_err = 0; inst = []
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
        inst.append({'curve': ci, 'tgt': k, 'p': p, 'r': r, 'n': n, 'Qx': Q[0], 'Qy': Q[1]})

def read_rows():
    blob = os.path.join(HERE, 'data.json')
    if os.path.exists(blob):
        d = json.load(open(blob))
        cols = json.loads(zlib.decompress(base64.b64decode(d['b64'])).decode())
        names = d['columns']
        rows = [{names[k]: cols[k][t] for k in range(len(names))} for t in range(len(cols[0]))]
        src = 'data.json'
    else:
        rows = []
        for line in open(os.path.join(HERE, 'runs.tsv')):
            t = line.rstrip('\n').split('\t')
            if len(t) != len(HEAD) + 40: continue
            rec = {nm: int(t[k]) for k, nm in enumerate(HEAD)}
            for k, nm in enumerate(FIELDS): rec[nm] = int(t[len(HEAD) + k])
            rows.append(rec)
        src = 'runs.tsv'
    bad = 0
    for rec in rows:
        d = inst[rec['i']]
        seed = (rec['i'] * 1000003 + BITS * 61) & 0xFFFFFFFF
        maxadds = 30 * math.isqrt(d['r'] // 6)
        if (rec.get('seed', seed) != seed or rec.get('maxadds', maxadds) != maxadds
            or rec['curve'] != d['curve'] or rec['tgt'] != d['tgt']): bad += 1
        rec['seed'], rec['maxadds'], rec['r'] = seed, maxadds, d['r']
    return rows, src, bad

rows, src, param_bad = read_rows()
seen, ded, dup_bad = {}, [], 0
for rec in rows:
    key = (rec['DB'], rec['emode'], rec['i'])
    if key in seen:
        if seen[key]['adds'] != rec['adds']: dup_bad += 1
        continue
    seen[key] = rec; ded.append(rec)
rows = ded
scal_bad = sum(1 for rec in rows if rec['solved'] != 1 or rec['k'] != inst[rec['i']]['n'])
censored = sum(1 for rec in rows if rec['solved'] != 1)
spot = 0
for rec in rows[::1997]:
    d = inst[rec['i']]
    if ec_mul(d['n'], tuple(curves[d['curve']]['P']), d['p']) != (d['Qx'], d['Qy']): spot += 1

IDEAL = math.sqrt(math.pi / 12) * math.sqrt(6)
def unit(rec): return rec['adds'] / math.sqrt(rec['r'] / 6) / IDEAL

# ---------- shape tests ----------
def fit_pure(xs):
    mu = sum(xs) / len(xs)
    return 0.0, mu / SQ_PI2

def fit_shift(xs):
    n = len(xs); mu = sum(xs) / n
    sd = math.sqrt(sum((x - mu) ** 2 for x in xs) / (n - 1))
    s = sd / SD_UNIT
    return mu - s * SQ_PI2, s

def ks(xs, d, s):
    n = len(xs); xs = sorted(xs); mx = 0.0
    for k, x in enumerate(xs):
        z = x - d
        F = 0.0 if z <= 0 else 1 - math.exp(-z * z / (2 * s * s))
        mx = max(mx, abs(F - k / n), abs((k + 1) / n - F))
    return mx

def boot_null(n, d, s, fitter, reps, seed):
    rng = random.Random(seed); out = []
    for _ in range(reps):
        sample = [d + s * math.sqrt(-2 * math.log(1 - rng.random())) for _ in range(n)]
        dd, ss = fitter(sample)
        out.append(ks(sample, dd, ss))
    out.sort(); return out

def cluster_boot_shift(by_curve, reps, seed):
    rng = random.Random(seed); keys = list(by_curve); out = []
    for _ in range(reps):
        sample = []
        for _ in range(len(keys)):
            g = by_curve[keys[rng.randrange(len(keys))]]
            sample += [g[rng.randrange(len(g))] for _ in range(len(g))]
        out.append(fit_shift(sample)[0])
    out.sort()
    return out[int(0.025 * len(out))], out[int(0.975 * len(out))]

cells = {}
for rec in rows:
    cells.setdefault((rec['DB'], rec['emode']), []).append(rec)

report = {}
for (DB, emode), sel in sorted(cells.items()):
    xs = [unit(r_) for r_ in sel]
    byc = {}
    for r_ in sel: byc.setdefault(r_['curve'], []).append(unit(r_))
    n = len(xs)
    dp, sp = fit_pure(xs); kp = ks(xs, dp, sp)
    nullp = boot_null(n, dp, sp, fit_pure, 250, 101 + DB)
    pp = sum(1 for v in nullp if v >= kp) / len(nullp)
    ds, ss = fit_shift(xs); kshift = ks(xs, ds, ss)
    nulls = boot_null(n, ds, ss, fit_shift, 250, 211 + DB)
    ps = sum(1 for v in nulls if v >= kshift) / len(nulls)
    dlo, dhi = cluster_boot_shift(byc, 400, 307 + DB)
    # the additive term in the same units as the cost
    scale = math.sqrt(sel[0]['r'] / 6) * IDEAL
    kappa = ds * scale / (W * 2 ** DB)
    kappa_lo, kappa_hi = dlo * scale / (W * 2 ** DB), dhi * scale / (W * 2 ** DB)
    mu = sum(xs) / n
    sd = math.sqrt(sum((x - mu) ** 2 for x in xs) / (n - 1))
    report['DB%02d_%s' % (DB, 'det' if emode == 2 else 'rand')] = {
        'n': n, 'mean': round(mu, 4), 'cv': round(sd / mu, 4), 'min_obs': round(min(xs), 4),
        'ks_pure': round(kp, 4), 'ks_pure_crit95': round(nullp[int(0.95 * len(nullp))], 4),
        'p_pure': round(pp, 3),
        'ks_shift': round(kshift, 4), 'ks_shift_crit95': round(nulls[int(0.95 * len(nulls))], 4),
        'p_shift': round(ps, 3),
        'd': round(ds, 4), 'd_ci': [round(dlo, 4), round(dhi, 4)],
        'min_obs_over_d': round(min(xs) / ds, 3) if ds > 0 else None,
        'kappa': round(kappa, 3), 'kappa_ci': [round(kappa_lo, 3), round(kappa_hi, 3)],
    }

# mean-difference estimate of kappa in the primary arm: least model dependent
det = {DB: report['DB%02d_det' % DB] for DB in DBS if 'DB%02d_det' % DB in report}
kappa_mean = {}
if 7 in det:
    base_scale = math.sqrt(cells[(7, 2)][0]['r'] / 6) * IDEAL
    for DB in DBS:
        if DB == 7 or DB not in det: continue
        dmean = (det[DB]['mean'] - det[7]['mean']) * base_scale
        kappa_mean['DB%02d' % DB] = round(dmean / (W * (2 ** DB - 2 ** 7)), 3)


# ---------- paired within-instance increment, the decisive measurement ----------
# Each instance carries the same seed at every DB, so cost(DB_hi) - cost(DB_lo) on the same
# instance measures the extra work the sparser DP density costs, free of the between-instance
# Rayleigh spread.  A constant additive term would make this increment a constant; a stochastic
# one makes it a distribution with mass near zero.
pair = {}
for emode, nm in ((2, 'det'), (1, 'rand')):
    bydb = {}
    for (DB, em), sel in cells.items():
        if em != emode: continue
        bydb[DB] = {r_['i']: unit(r_) for r_ in sel}
    if 7 not in bydb: continue
    for DB in DBS:
        if DB == 7 or DB not in bydb: continue
        common = sorted(set(bydb[7]) & set(bydb[DB]))
        inc = [bydb[DB][i] - bydb[7][i] for i in common]
        n = len(inc); mu = sum(inc) / n
        sd = math.sqrt(sum((v - mu) ** 2 for v in inc) / (n - 1))
        inc_s = sorted(inc)
        scale = math.sqrt(cells[(DB, emode)][0]['r'] / 6) * IDEAL
        pair['%s_DB07_to_DB%02d' % (nm, DB)] = {
            'n': n, 'mean': round(mu, 4), 'sd': round(sd, 4),
            'cv': round(sd / mu, 3) if mu else None,
            'frac_negative': round(sum(1 for v in inc if v < 0) / n, 4),
            'frac_below_10pct_of_mean': round(sum(1 for v in inc if v < 0.1 * mu) / n, 4),
            'q05': round(inc_s[int(0.05 * n)], 4), 'median': round(inc_s[n // 2], 4),
            'q95': round(inc_s[int(0.95 * n)], 4),
            'kappa_from_increment': round(mu * scale / (W * (2 ** DB - 2 ** 7)), 3),
        }

headline = {
 'rows_total': len(rows), 'source': src, 'curves_certified': NCURVE - cert_err,
 'cert_errors': cert_err, 'instances': len(inst), 'scalar_mismatches': scal_bad,
 'censored': censored, 'param_mismatches': param_bad,
 'duplicate_rows_that_disagreed': dup_bad, 'target_rule_spotchecks_failed': spot,
 'P1_pure_passes_DB7_det': report['DB07_det']['p_pure'] > 0.05,
 'P1_pure_fails_DB14_det': report['DB14_det']['p_pure'] <= 0.05,
 'P2_shift_passes_all_det': all(report['DB%02d_det' % DB]['p_shift'] > 0.05 for DB in DBS),
 'P3_kappa_in_range_det': {('DB%02d' % DB): (0.43 <= report['DB%02d_det' % DB]['kappa'] <= 0.70)
                            for DB in DBS},
 'P4_min_obs_above_d_det': all((report['DB%02d_det' % DB]['d'] <= 0) or
                               (report['DB%02d_det' % DB]['min_obs'] >= report['DB%02d_det' % DB]['d'])
                               for DB in DBS),
 'kappa_det': {('DB%02d' % DB): report['DB%02d_det' % DB]['kappa'] for DB in DBS},
 'kappa_from_mean_difference': kappa_mean,
 'increment_kappa_det': {k.split('_to_')[1]: v['kappa_from_increment']
                         for k, v in pair.items() if k.startswith('det_')},
 'increment_cv_det': {k.split('_to_')[1]: v['cv'] for k, v in pair.items() if k.startswith('det_')},
 'increment_frac_below_10pct_det': {k.split('_to_')[1]: v['frac_below_10pct_of_mean']
                                    for k, v in pair.items() if k.startswith('det_')},
 'rand_pure_passes_all': all(report['DB%02d_rand' % DB]['p_pure'] > 0.05 for DB in DBS),
 'rand_p_pure': {('DB%02d' % DB): report['DB%02d_rand' % DB]['p_pure'] for DB in DBS},
 'mean_cost_rand': {('DB%02d' % DB): report['DB%02d_rand' % DB]['mean'] for DB in DBS},
 'det_p_pure': {('DB%02d' % DB): report['DB%02d_det' % DB]['p_pure'] for DB in DBS},
 'det_p_shift': {('DB%02d' % DB): report['DB%02d_det' % DB]['p_shift'] for DB in DBS},
 'det_cv': {('DB%02d' % DB): report['DB%02d_det' % DB]['cv'] for DB in DBS},
 'mean_cost_det': {('DB%02d' % DB): report['DB%02d_det' % DB]['mean'] for DB in DBS},
}
print(json.dumps(report, indent=1, sort_keys=True))
print()
print(json.dumps(pair, indent=1, sort_keys=True))
print()
print('ECDLP_RESULT_JSON: ' + json.dumps(headline, sort_keys=True))

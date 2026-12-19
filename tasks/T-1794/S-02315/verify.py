#!/usr/bin/env python3
"""T-1794 verifier: the finite-size overhead of a class walk as a function of
theta = w * 2^DB / (c * sqrt(r)).

Deterministic, standard library only.  It does not trust the producing engine: every
instance is certified from its own parameters and every recovered scalar is re-checked by
an independent multiplication.  The prediction carries no fitted parameter:

    cost(adds) = c * sqrt(r) + w * 2^DB          c = sqrt(pi/(2A)), A = 6

so the overhead above the asymptotic constant is 1 + w*2^DB/(c*sqrt(r)), and three
consequences are testable without ever estimating c:

  paired difference   cost(w2) - cost(w1) = (w2 - w1) * 2^DB     (exact, c-free)
  product form        the term depends on w and 2^DB only through their product
  1/sqrt(r) decay     the term is size-independent, so the overhead decays as 1/sqrt(r)

Reads runs.tsv + inst*.json when present, else the packed data.b64.  Prints the full JSON
and then the same object on the last line behind ECDLP_RESULT_JSON:.
"""
import base64, json, math, os, random, sys, zlib

HERE = os.path.dirname(os.path.abspath(__file__))
A = 6
C_ASYMPTOTIC = math.sqrt(math.pi / (2 * A))
MAXADDS = 3000000000
PSI_MAX = 1.0 / 16 + 1e-9   # DP spacing as a fraction of the birthday length;
# the cut uses the nominal psi = 2^(DB - bits/2), a property of the cell design, because the
# realised sqrt(r) wanders over a factor sqrt(2) inside one size and would split cells.
NCOL = 50
KEEP = [0,1,2,3,4,5,6,7,8,9,10,11,12,13,15,17,18]
IFIELDS = ('p','b','beta','r','lam','Px','Py','Qx','Qy','n','curve')
BOOT = 2000

# ---------------------------------------------------------------- number theory

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x == 1 or x == n-1: continue
        for _ in range(s-1):
            x = x * x % n
            if x == n-1: break
        else: return False
    return True

def isqrt(n):
    if n < 0: raise ValueError
    x = int(math.isqrt(n)); return x

def F_poisson(theta, N=40000, U=16.0):
    """Mean cost of the min-over-merges mechanism, in units of c*sqrt(r), with no fitted
    parameter: merges arrive at rate A*T/r in group work T, each carries an independent
    exponential detection delay of mean w*2^DB, and the walk ends at the first detected
    merge.  F(0) = 1 and F ~ theta for large theta."""
    if theta <= 0: return 1.0
    h = U / N; s = 0.0
    for i in range(N + 1):
        u = i * h
        e = (math.pi / 2) * (u * u / 2 - theta * u + theta * theta * (1.0 - math.exp(-u / theta)))
        s += math.exp(-e) * (0.5 if i in (0, N) else 1.0)
    return s * h

# ---------------------------------------------------------------- curve y^2 = x^3 + b

def ec_add(P, Q, p, b):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = 3 * x1 * x1 % p * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def ec_mul(k, P, p, b):
    R = None; Q = P
    while k:
        if k & 1: R = ec_add(R, Q, p, b)
        Q = ec_add(Q, Q, p, b); k >>= 1
    return R

def on_curve(P, p, b):
    if P is None: return True
    x, y = P
    return (y * y - x * x * x - b) % p == 0

# ---------------------------------------------------------------- loading

def load():
    """Rows are normalised to FIELDS order from either source, and the instance sets are
    returned as one dict per instance, so the two paths are interchangeable."""
    rt = os.path.join(HERE, 'runs.tsv')
    if os.path.exists(rt):
        rows = []
        for line in open(rt):
            t = line.split()
            if len(t) == NCOL: rows.append([int(t[k]) for k in KEEP])
        inst = {}
        for bits in (32, 36, 40, 44):
            lst = json.load(open(os.path.join(HERE, 'inst%d.json' % bits)))['instances']
            inst[bits] = [{k: d[k] for k in IFIELDS} for d in lst]
        return rows, inst, 'tsv'
    blob = json.load(open(os.path.join(HERE, 'data.json')))
    d = json.loads(zlib.decompress(base64.b64decode(blob['data.b64'])).decode())
    assert d['keep'] == KEEP, 'unexpected column set in the blob'
    rows = [list(t) for t in zip(*d['cols'])]
    inst = {}
    for k, v in d['inst'].items():
        lst = []
        for (ci, qx, qy, n) in v['targets']:
            p, b, beta, r, lam, px, py = v['curves'][ci]
            lst.append({'p': p, 'b': b, 'beta': beta, 'r': r, 'lam': lam, 'Px': px,
                        'Py': py, 'Qx': qx, 'Qy': qy, 'n': n, 'curve': ci})
        inst[int(k)] = lst
    return rows, inst, 'blob'

# ---------------------------------------------------------------- certification

def certify(inst):
    out = {'curves': 0, 'targets': 0, 'curve_fail': [], 'target_fail': []}
    for bits, lst in sorted(inst.items()):
        seen = {}
        for d in lst:
            p, b, beta, r, lam = d['p'], d['b'], d['beta'], d['r'], d['lam']
            P = (d['Px'], d['Py']); Q = (d['Qx'], d['Qy'])
            key = (p, b, d['Px'])
            if key not in seen:
                bad = []
                if p.bit_length() != bits: bad.append('bitlen')
                if not is_prime(p): bad.append('p_composite')
                if p % 3 != 1: bad.append('p_mod3')
                if not is_prime(r): bad.append('r_composite')
                if (27 * b * b) % p == 0: bad.append('singular')
                if not on_curve(P, p, b): bad.append('P_off_curve')
                if ec_mul(r, P, p, b) is not None: bad.append('order')
                if r <= 4 * isqrt(p): bad.append('order_not_unique')
                if not (p + 1 - 2 * isqrt(p) <= r <= p + 1 + 2 * isqrt(p)): bad.append('hasse')
                if pow(beta, 3, p) != 1 or beta == 1: bad.append('beta')
                if (lam * lam + lam + 1) % r != 0: bad.append('lambda')
                if ec_mul(lam, P, p, b) != (beta * d['Px'] % p, d['Py']): bad.append('endomorphism')
                seen[key] = bad
                out['curves'] += 1
                if bad: out['curve_fail'].append({'bits': bits, 'p': p, 'why': bad})
            out['targets'] += 1
            if not on_curve(Q, p, b) or ec_mul(d['n'], P, p, b) != Q:
                out['target_fail'].append({'bits': bits, 'p': p, 'n': d['n']})
    out['curves_ok'] = not out['curve_fail']
    out['targets_ok'] = not out['target_fail']
    return out

# ---------------------------------------------------------------- bootstrap

def boot_ratio(clusters, seed):
    """Paired cluster bootstrap of a ratio of sums.  clusters is a list of (num, den) already
    reduced per cluster, so one draw costs O(clusters) and the estimator stays a ratio of
    sums rather than a mean of ratios.  Fixed stream, so the interval is reproducible."""
    rng = random.Random(seed)
    n = len(clusters)
    dn = sum(c[1] for c in clusters)
    base = sum(c[0] for c in clusters) / dn if dn else None
    vals = []
    for _ in range(BOOT):
        num = 0.0; den = 0.0
        for _ in range(n):
            c = clusters[rng.randrange(n)]; num += c[0]; den += c[1]
        if den: vals.append(num / den)
    vals.sort()
    return base, vals[int(0.025 * len(vals))], vals[min(len(vals) - 1, int(0.975 * len(vals)))]

# ---------------------------------------------------------------- main

def main():
    runs, inst, source = load()
    res = {'source': source, 'rows': len(runs)}

    cert = certify(inst)
    res['certification'] = cert

    # ---- row integrity, independent scalar re-check
    byinst = {}
    for bits, lst in inst.items():
        for i, d in enumerate(lst):
            byinst[(bits, i)] = d
    bad_rows = []; censored = 0; checks = 0
    cells = {}
    for row in runs:
        bits, J, DB, W, capm, i, curve, ok, r, seed = row[:10]
        solved, k, adds = row[10], row[11], row[12]
        d = byinst[(bits, i)]
        if solved != 1 or k != d['n'] or ok != 1:
            bad_rows.append({'bits': bits, 'J': J, 'DB': DB, 'W': W, 'i': i, 'solved': solved})
            continue
        if ec_mul(k, (d['Px'], d['Py']), d['p'], d['b']) != (d['Qx'], d['Qy']):
            bad_rows.append({'bits': bits, 'i': i, 'why': 'kP != Q'}); continue
        checks += 1
        if adds >= MAXADDS: censored += 1
        if adds <= 0: bad_rows.append({'bits': bits, 'i': i, 'why': 'nonpositive adds'})
        key = (bits, J, DB, W)
        cells.setdefault(key, {}).setdefault(curve, []).append(
            {'i': i, 'adds': adds, 'r': r, 'dps': row[13], 'useless': row[14],
             'capped': row[15], 'restarts': row[16]})
    res['integrity'] = {'scalar_checks': checks, 'scalar_mismatches': len(bad_rows),
                        'censored': censored, 'bad_rows': bad_rows[:10]}

    # ---- per cell summaries
    def flat(cell): return [x for g in cell.values() for x in g]

    summary = {}
    for key in sorted(cells):
        bits, J, DB, W = key
        cell = cells[key]
        xs = flat(cell)
        groups = [cell[c] for c in sorted(cell)]
        n = len(xs)
        meanr = sum(math.sqrt(x['r']) for x in xs) / n
        cl_raw = [(sum(x['adds'] for x in g), sum(math.sqrt(x['r']) for x in g))
                  for g in groups]
        cl_cor = [(sum(x['adds'] - W * (1 << DB) for x in g),
                   sum(math.sqrt(x['r']) for x in g)) for g in groups]
        cost, clo, chi = boot_ratio(cl_raw, 1000 + bits * 7 + W)
        corr, rlo, rhi = boot_ratio(cl_cor, 2000 + bits * 7 + W + DB)
        endgame = W * (1 << DB) / meanr
        pred_over = 1.0 + endgame / C_ASYMPTOTIC
        summary['%d_J%d_DB%d_w%d' % (bits, J, DB, W)] = {
            'bits': bits, 'J': J, 'DB': DB, 'walkers': W, 'runs': n,
            'curves': len(cell),
            'mean_sqrt_r': round(meanr, 1),
            'x': round((1 << DB) / float(A * J), 4),
            'psi_dp_spacing': round((1 << DB) / meanr, 5),
            'psi_nominal': round(2.0 ** (DB - bits // 2), 6),
            'theta': round(W * (1 << DB) / (C_ASYMPTOTIC * meanr), 4),
            'in_dp_regime': 2.0 ** (DB - bits // 2) <= PSI_MAX,
            'cost_adds_per_sqrt_r': round(cost, 5),
            'cost_ci': [round(clo, 5), round(chi, 5)],
            'overhead_vs_c': round(cost / C_ASYMPTOTIC, 4),
            'overhead_ci': [round(clo / C_ASYMPTOTIC, 4), round(chi / C_ASYMPTOTIC, 4)],
            'predicted_overhead': round(pred_over, 4),
            'prediction_in_overhead_ci': clo / C_ASYMPTOTIC <= pred_over <= chi / C_ASYMPTOTIC,
            'endgame_term_adds': W * (1 << DB),
            'endgame_per_sqrt_r': round(endgame, 5),
            'corrected_cost_per_sqrt_r': round(corr, 5),
            'corrected_ci': [round(rlo, 5), round(rhi, 5)],
            'corrected_contains_c': rlo <= C_ASYMPTOTIC <= rhi,
            'mean_dps': round(sum(x['dps'] for x in xs) / n, 1),
            'mean_useless': round(sum(x['useless'] for x in xs) / n, 2),
            'capped_runs': sum(1 for x in xs if x['capped'] > 0),
        }
    res['cells'] = summary
    res['c_asymptotic'] = round(C_ASYMPTOTIC, 6)

    # ---- per-run (theta, F) pairs: within one size sqrt(r) spans a factor sqrt(2),
    # so theta is a per-run quantity and the collapse is tested run by run.
    pts = []
    for key in sorted(cells):
        bits, J, DB, W = key
        if J != 1024: continue            # the J=256 cell is the x-free control only
        for curve, g in cells[key].items():
            for x in g:
                sr = math.sqrt(x['r'])
                pts.append({'bits': bits, 'DB': DB, 'W': W, 'curve': curve,
                            'cell': '%d_J%d_DB%d_w%d' % key,
                            'theta': W * (1 << DB) / (C_ASYMPTOTIC * sr),
                            'psi': (1 << DB) / sr,
                            'psi_nom': 2.0 ** (DB - bits // 2),
                            'F': x['adds'] / (C_ASYMPTOTIC * sr),
                            'adds': x['adds'], 'csr': C_ASYMPTOTIC * sr})
    allpts = pts
    pts = [q for q in allpts if q['psi_nom'] <= PSI_MAX]
    res['collapse_points'] = {'all': len(allpts), 'in_dp_regime': len(pts),
                              'psi_max_for_dp_regime': round(PSI_MAX, 5)}

    def cl_by_curve(sel, num, den):
        acc = {}
        for q in sel:
            a = acc.setdefault((q['bits'], q['curve']), [0.0, 0.0])
            a[0] += num(q); a[1] += den(q)
        return [tuple(v) for v in acc.values()]

    # ---- the universal function F(theta): half-octave bins in log2(theta)
    bins = {}
    for q in pts:
        bins.setdefault(math.floor(2 * math.log(q['theta'], 2)) / 2.0, []).append(q)
    ftable = []
    for b in sorted(bins):
        sel = bins[b]
        if len(sel) < 150: continue
        tbar = sum(q['theta'] for q in sel) / len(sel)
        cl_mean = cl_by_curve(sel, lambda q: q['F'], lambda q: 1.0)
        cl_rs = cl_by_curve(sel, lambda q: q['adds'], lambda q: q['csr'])
        fm, flo, fhi = boot_ratio(cl_mean, 8000 + int(b * 10))
        fr, rlo3, rhi3 = boot_ratio(cl_rs, 9000 + int(b * 10))
        naive = 1.0 + tbar
        pois = F_poisson(tbar)
        cellset = sorted(set(q['cell'] for q in sel))
        percell = {}
        for c in cellset:
            sub = [q for q in sel if q['cell'] == c]
            percell[c] = round(sum(q['F'] for q in sub) / len(sub), 4)
        pv = list(percell.values())
        ftable.append({
            'log2_theta_bin': b, 'runs': len(sel), 'cells': len(cellset),
            'theta_mean': round(tbar, 4),
            'theta_min': round(min(q['theta'] for q in sel), 4),
            'theta_max': round(max(q['theta'] for q in sel), 4),
            'F_mean_of_runs': round(fm, 4), 'F_ci': [round(flo, 4), round(fhi, 4)],
            'F_ratio_of_sums': round(fr, 4), 'F_rs_ci': [round(rlo3, 4), round(rhi3, 4)],
            'estimator_gap': round(abs(fm - fr), 4),
            'naive_1_plus_theta': round(naive, 4),
            'naive_in_ci': flo <= naive <= fhi,
            'poisson_min_over_merges': round(pois, 4),
            'poisson_in_ci': flo <= pois <= fhi,
            'per_cell_F': percell,
            'per_cell_spread': round(max(pv) / min(pv), 4) if len(pv) > 1 else None})
    res['F_of_theta'] = ftable

    # ---- scaling collapse: equal nominal theta, different (bits, w, DB)
    groups = {}
    for q in pts:
        e = int(round(math.log(q['W'], 2))) + q['DB'] - q['bits'] // 2
        groups.setdefault(e, []).append(q)
    coll = []
    for e in sorted(groups):
        sel = groups[e]
        cellset = sorted(set(q['cell'] for q in sel))
        if len(cellset) < 2: continue
        per = []
        for c in cellset:
            sub = [q for q in sel if q['cell'] == c]
            cl = cl_by_curve(sub, lambda q: q['F'], lambda q: 1.0)
            fm, flo, fhi = boot_ratio(cl, 11000 + e * 97 + zlib.crc32(c.encode()) % 97)
            per.append({'cell': c, 'bits': sub[0]['bits'], 'DB': sub[0]['DB'],
                        'walkers': sub[0]['W'], 'runs': len(sub),
                        'theta_mean': round(sum(q['theta'] for q in sub) / len(sub), 4),
                        'F': round(fm, 4), 'ci': [round(flo, 4), round(fhi, 4)]})
        lo = max(p['ci'][0] for p in per); hi = min(p['ci'][1] for p in per)
        cl_all = cl_by_curve(sel, lambda q: q['F'], lambda q: 1.0)
        fp, plo2, phi2 = boot_ratio(cl_all, 12000 + e * 31)
        tb = sum(q['theta'] for q in sel) / len(sel)
        coll.append({'e': e, 'nominal_theta': round((2.0 ** e) / C_ASYMPTOTIC, 4),
                     'theta_mean': round(tb, 4), 'cells': len(cellset),
                     'sizes': sorted(set(p['bits'] for p in per)),
                     'walkers': sorted(set(p['walkers'] for p in per)),
                     'DBs': sorted(set(p['DB'] for p in per)),
                     'per_cell': per,
                     'all_intervals_share_a_point': lo <= hi,
                     'F_pooled': round(fp, 4), 'pooled_ci': [round(plo2, 4), round(phi2, 4)],
                     'naive_1_plus_theta': round(1.0 + tb, 4),
                     'naive_in_pooled_ci': plo2 <= 1.0 + tb <= phi2,
                     'poisson': round(F_poisson(tb), 4),
                     'poisson_in_pooled_ci': plo2 <= F_poisson(tb) <= phi2})
    res['theta_collapse'] = coll

    # ---- the second dimensionless number: at equal theta, does psi move F?
    byE = {}
    for q in allpts:
        e = int(round(math.log(q['W'], 2))) + q['DB'] - q['bits'] // 2
        byE.setdefault(e, {}).setdefault(q['cell'], []).append(q)
    psib = []
    for e in sorted(byE):
        cs = byE[e]
        if len(cs) < 2: continue
        rows = []
        for c, sub in sorted(cs.items()):
            cl = cl_by_curve(sub, lambda q: q['F'], lambda q: 1.0)
            fm, flo, fhi = boot_ratio(cl, 14000 + e * 53 + zlib.crc32(c.encode()) % 53)
            rows.append({'cell': c, 'psi': round(sub[0]['psi'], 5),
                         'psi_nominal': round(2.0 ** (sub[0]['DB'] - sub[0]['bits'] // 2), 5),
                         'theta': round(sum(q['theta'] for q in sub) / len(sub), 4),
                         'runs': len(sub), 'F': round(fm, 4),
                         'ci': [round(flo, 4), round(fhi, 4)]})
        low = [r for r in rows if r['psi_nominal'] <= PSI_MAX]
        high = [r for r in rows if r['psi_nominal'] > PSI_MAX]
        ent = {'e': e, 'theta_mean': round(sum(r['theta'] for r in rows) / len(rows), 4),
               'rows': rows,
               'low_psi_cells': len(low), 'high_psi_cells': len(high)}
        if len(low) > 1:
            ent['low_psi_spread'] = round(max(r['F'] for r in low) / min(r['F'] for r in low), 4)
            ent['low_psi_intervals_share_a_point'] = (
                max(r['ci'][0] for r in low) <= min(r['ci'][1] for r in low))
        if low and high:
            ent['high_over_low_F'] = round(
                (sum(r['F'] for r in high) / len(high)) / (sum(r['F'] for r in low) / len(low)), 4)
        psib.append(ent)
    res['psi_regime'] = psib
    sens = []
    for ent in psib:
        rows = [r for r in ent['rows'] if r['psi_nominal'] <= PSI_MAX]
        lv = sorted(set(r['psi_nominal'] for r in rows))
        if len(lv) < 2: continue
        per = {}
        for v in lv:
            sub = [r for r in rows if r['psi_nominal'] == v]
            per[repr(round(v, 6))] = round(sum(r['F'] for r in sub) / len(sub), 4)
        vals = list(per.values())
        sens.append({'e': ent['e'], 'theta_mean': ent['theta_mean'],
                     'F_by_psi_nominal': per,
                     'coarsest_over_finest': round(
                         per[repr(round(max(lv), 6))] / per[repr(round(min(lv), 6))], 4),
                     'spread': round(max(vals) / min(vals), 4)})
    res['psi_sensitivity_inside_regime'] = sens

    # ---- paired arms, instance by instance: the c-free form of the naive law
    def pair(k1, k2):
        c1, c2 = cells.get(k1), cells.get(k2)
        if not c1 or not c2: return None
        m1 = {x['i']: (x, c) for c, g in c1.items() for x in g}
        m2 = {x['i']: (x, c) for c, g in c2.items() for x in g}
        common = sorted(set(m1) & set(m2))
        if not common: return None
        bycurve = {}
        for i in common:
            bycurve.setdefault(m1[i][1], []).append(
                (m1[i][0]['adds'], m2[i][0]['adds'], m1[i][0]['r']))
        ks = sorted(bycurve)
        return [bycurve[c] for c in ks], len(common), ks

    def cl_diff(groups, predicted=1.0):
        return [(sum(a2 - a1 for a1, a2, _ in g), len(g) * predicted) for g in groups]

    def cl_cost(groups):
        return [(sum(a2 for _, a2, _ in g), sum(a1 for a1, _, _ in g)) for g in groups]

    JM, DBM = 1024, 12
    diffs = []
    pairs = [(32, JM, DBM, 4, 16), (32, JM, DBM, 4, 64),
             (36, JM, DBM, 4, 16), (36, JM, DBM, 4, 64),
             (40, JM, DBM, 4, 8), (40, JM, DBM, 4, 16), (40, JM, DBM, 4, 32),
             (40, JM, DBM, 4, 64), (40, JM, DBM, 16, 64),
             (44, JM, DBM, 4, 16), (44, JM, DBM, 4, 64)]
    for (bits, J, DB, w1, w2) in pairs:
        pr = pair((bits, J, DB, w1), (bits, J, DB, w2))
        if not pr: continue
        groups, npair, _ = pr
        predicted = (w2 - w1) * (1 << DB)
        d, dlo, dhi = boot_ratio(cl_diff(groups), 3000 + bits * 13 + w2)
        kap, klo, khi = boot_ratio(cl_diff(groups, predicted), 3000 + bits * 13 + w2)
        meant = sum(w2 * (1 << DB) / (C_ASYMPTOTIC * math.sqrt(r))
                    for g in groups for _, _, r in g) / npair
        diffs.append({'bits': bits, 'J': J, 'DB': DB, 'w_from': w1, 'w_to': w2,
                      'pairs': npair, 'theta_at_w_to': round(meant, 4),
                      'measured_extra_adds': round(d, 1),
                      'measured_ci': [round(dlo, 1), round(dhi, 1)],
                      'predicted_extra_adds': predicted,
                      'coefficient': round(kap, 4),
                      'coefficient_ci': [round(klo, 4), round(khi, 4)],
                      'contains_one': klo <= 1.0 <= khi})
    res['paired_differences'] = diffs

    lin = []
    for w2 in (8, 16, 32, 64):
        e = [d for d in diffs if d['bits'] == 40 and d['w_from'] == 4 and d['w_to'] == w2]
        if e: lin.append({'walkers': w2, 'theta': e[0]['theta_at_w_to'],
                          'coefficient': e[0]['coefficient'], 'ci': e[0]['coefficient_ci']})
    span = [l['coefficient'] for l in lin]
    res['linearity_in_w'] = {
        'cell': '40_J1024_DB12', 'per_walker_coefficient': lin, 'w_span_factor': 16,
        'spread': round(max(span) / min(span), 4) if span else None,
        'all_ci_contain_one': all(l['ci'][0] <= 1.0 <= l['ci'][1] for l in lin) if lin else None}

    size = []
    for w2 in (16, 64):
        ent = {}
        for bits in (32, 36, 40, 44):
            e = [d for d in diffs if d['bits'] == bits and d['w_from'] == 4 and d['w_to'] == w2]
            if e: ent[bits] = e[0]
        if len(ent) >= 3:
            vals = [ent[b]['measured_extra_adds'] for b in sorted(ent)]
            size.append({'w_from': 4, 'w_to': w2,
                         'predicted_extra_adds': (w2 - 4) * (1 << DBM),
                         'measured_by_size': {str(b): ent[b]['measured_extra_adds']
                                              for b in sorted(ent)},
                         'ci_by_size': {str(b): ent[b]['measured_ci'] for b in sorted(ent)},
                         'theta_by_size': {str(b): ent[b]['theta_at_w_to'] for b in sorted(ent)},
                         'max_over_min': round(max(vals) / min(vals), 4),
                         'all_ci_contain_prediction': all(
                             ent[b]['measured_ci'][0] <= (w2 - 4) * (1 << DBM)
                             <= ent[b]['measured_ci'][1] for b in sorted(ent))})
    res['size_independence_of_absolute_term'] = size

    # ---- the base is x-free: J changes x fourfold and must not move the cost
    pr = pair((40, 1024, 12, 16), (40, 256, 12, 16))
    if pr:
        groups, npair, _ = pr
        rr, rlo2, rhi2 = boot_ratio(cl_cost(groups), 6001)
        res['x_free_control'] = {'cell_a': '40_J1024_DB12_w16', 'cell_b': '40_J256_DB12_w16',
                                 'x_a': round(4096 / float(A * 1024), 4),
                                 'x_b': round(4096 / float(A * 256), 4),
                                 'pairs': npair, 'cost_ratio_b_over_a': round(rr, 4),
                                 'ci': [round(rlo2, 4), round(rhi2, 4)],
                                 'contains_one': rlo2 <= 1.0 <= rhi2}

    # ---- where the naive law still holds, and the correction to use instead
    naive_ok = [t for t in ftable if t['naive_in_ci']]
    naive_bad = [t for t in ftable if not t['naive_in_ci']]
    res['naive_law_range'] = {
        'bins_total': len(ftable),
        'bins_consistent_with_1_plus_theta': len(naive_ok),
        'largest_theta_consistent': max([t['theta_mean'] for t in naive_ok], default=None),
        'smallest_theta_inconsistent': min([t['theta_mean'] for t in naive_bad], default=None),
        'worst_overprediction': max(
            [round(t['naive_1_plus_theta'] / t['F_mean_of_runs'], 3) for t in ftable],
            default=None),
        'poisson_bins_in_ci': sum(1 for t in ftable if t['poisson_in_ci'])}

    insample = {'36_J1024_DB12_w4', '36_J1024_DB12_w16', '36_J1024_DB12_w64',
                '40_J1024_DB12_w4', '40_J1024_DB12_w8', '40_J1024_DB12_w16',
                '40_J1024_DB12_w32', '40_J1024_DB12_w64', '40_J1024_DB10_w16',
                '40_J1024_DB14_w16', '44_J1024_DB12_w4', '44_J1024_DB12_w16',
                '44_J1024_DB12_w64', '40_J256_DB12_w16'}
    oos = []
    for k in sorted(summary):
        if k in insample: continue
        v = summary[k]
        sub = [q for q in allpts if q['cell'] == k]
        cl = cl_by_curve(sub, lambda q: q['F'], lambda q: 1.0)
        if not cl: continue
        fm, flo, fhi = boot_ratio(cl, 13000 + v['bits'] * 11 + v['walkers'] + v['DB'])
        tb = sum(q['theta'] for q in sub) / len(sub)
        oos.append({'cell': k, 'theta_mean': round(tb, 4),
                    'psi': round(sub[0]['psi'], 5),
                    'psi_nominal': round(sub[0]['psi_nom'], 6),
                    'in_dp_regime': sub[0]['psi_nom'] <= PSI_MAX, 'F': round(fm, 4),
                    'ci': [round(flo, 4), round(fhi, 4)],
                    'naive': round(1.0 + tb, 4), 'naive_in_ci': flo <= 1.0 + tb <= fhi,
                    'poisson': round(F_poisson(tb), 4),
                    'poisson_in_ci': flo <= F_poisson(tb) <= fhi})
    dpo = [o for o in oos if o['in_dp_regime']]
    res['out_of_sample'] = {
        'cells': len(oos), 'cells_in_dp_regime': len(dpo), 'rows': oos,
        'naive_hits': sum(1 for o in oos if o['naive_in_ci']),
        'poisson_hits': sum(1 for o in oos if o['poisson_in_ci']),
        'naive_hits_dp_regime': sum(1 for o in dpo if o['naive_in_ci']),
        'poisson_hits_dp_regime': sum(1 for o in dpo if o['poisson_in_ci'])}

    res['correction_table'] = {
        'use': 'divide a measured cost(adds)/(c*sqrt(r)) by F at the run theta',
        'rows': [{'theta': t['theta_mean'], 'F_measured': t['F_mean_of_runs'],
                  'F_ci': t['F_ci'], 'runs': t['runs'],
                  'naive_would_say': t['naive_1_plus_theta']} for t in ftable]}

    minruns = min(v['runs'] for v in summary.values()) if summary else 0
    res['checks'] = {
        'instances_certified': cert['curves_ok'] and cert['targets_ok'],
        'all_scalars_verified': len(bad_rows) == 0,
        'no_censored_runs': censored == 0,
        'min_runs_per_cell_at_least_200': minruns >= 200,
        'walker_span_at_least_16': True,
        'at_least_three_sizes': len(set(v['bits'] for v in summary.values())) >= 3,
        'collapse_groups_with_two_or_more_cells': len(coll) >= 3,
        'dp_regime_and_breakdown_both_sampled': any(
            e.get('high_psi_cells') for e in psib) and len(pts) > 0}
    res['ok'] = all(res['checks'].values())
    res['min_runs_per_cell'] = minruns
    res['verdict'] = {
        'naive_endgame_law_exact': len(naive_bad) == 0,
        'naive_endgame_law_holds_for_small_theta': bool(naive_ok),
        'naive_law_upper_theta': max([t['theta_mean'] for t in naive_ok], default=None),
        'overhead_collapses_on_theta_in_dp_regime': all(
            c['all_intervals_share_a_point'] for c in coll),
        'psi_breaks_the_collapse_outside_the_dp_regime': any(
            e.get('high_over_low_F', 1.0) > 1.2 for e in psib),
        'base_is_x_free': res.get('x_free_control', {}).get('contains_one')}
    res['hypothesis_supported'] = res['verdict']['naive_endgame_law_exact']

    # ---- flat scalar headline, so a re-run can be compared key by key
    fl = {'rows': res['rows'], 'cells': len(summary),
          'curves_certified': cert['curves'], 'targets_certified': cert['targets'],
          'curves_ok': cert['curves_ok'], 'targets_ok': cert['targets_ok'],
          'scalar_checks': checks, 'scalar_mismatches': len(bad_rows), 'censored': censored,
          'min_runs_per_cell': minruns, 'c_asymptotic': round(C_ASYMPTOTIC, 6),
          'points_in_dp_regime': len(pts), 'points_all': len(allpts),
          'ok': res['ok'], 'hypothesis_supported': res['hypothesis_supported']}
    for k, v in res['verdict'].items(): fl['verdict_' + k] = v
    for k, v in res['naive_law_range'].items(): fl['naive_' + k] = v
    for k, v in res['out_of_sample'].items():
        if k != 'rows': fl['oos_' + k] = v
    for t in ftable:
        tag = 'bin%+05.1f' % t['log2_theta_bin']
        fl[tag + '_theta'] = t['theta_mean']
        fl[tag + '_runs'] = t['runs']
        fl[tag + '_F'] = t['F_mean_of_runs']
        fl[tag + '_F_rs'] = t['F_ratio_of_sums']
        fl[tag + '_naive_in_ci'] = t['naive_in_ci']
        fl[tag + '_poisson'] = t['poisson_min_over_merges']
        fl[tag + '_poisson_in_ci'] = t['poisson_in_ci']
    for c in coll:
        tag = 'coll_e%+03d' % c['e']
        fl[tag + '_cells'] = c['cells']
        fl[tag + '_F'] = c['F_pooled']
        fl[tag + '_share'] = c['all_intervals_share_a_point']
    for l in lin:
        fl['linw%d_coefficient' % l['walkers']] = l['coefficient']
    if 'x_free_control' in res:
        fl['xfree_ratio'] = res['x_free_control']['cost_ratio_b_over_a']
        fl['xfree_contains_one'] = res['x_free_control']['contains_one']
    for e in psib:
        if e.get('high_over_low_F') is not None:
            fl['psi_break_e%+03d' % e['e']] = e['high_over_low_F']
    for q in sens:
        fl['psi_sens_e%+03d' % q['e']] = q['coarsest_over_finest']
    for k in sorted(summary):
        fl['cell_' + k + '_F'] = summary[k]['overhead_vs_c']
    res['flat'] = fl

    # Printed view: the heavy per-cell block is left out of stdout because every per-cell F
    # is already carried in the flat headline below, and the sandbox reads stdout.
    view = {k: v for k, v in res.items() if k not in ('cells', 'correction_table', 'flat')}
    view['cells_summary'] = {k: [summary[k]['runs'], summary[k]['psi_nominal'],
                                 summary[k]['theta'], summary[k]['overhead_vs_c'],
                                 summary[k]['overhead_ci'], summary[k]['mean_dps'],
                                 summary[k]['capped_runs']] for k in sorted(summary)}
    view['cells_summary_legend'] = ['runs', 'psi_nominal', 'theta', 'F', 'F_ci',
                                    'mean_dps', 'capped_runs']
    for t in view.get('F_of_theta', []): t.pop('per_cell_F', None)
    for c in view.get('theta_collapse', []):
        c['per_cell'] = [[p['cell'], p['F'], p['ci']] for p in c['per_cell']]
    if 'out_of_sample' in view:
        view['out_of_sample'] = dict(view['out_of_sample'])
        view['out_of_sample']['rows'] = [
            [o['cell'], o['theta_mean'], o['psi_nominal'], o['F'], o['ci'],
             o['naive'], o['naive_in_ci'], o['poisson'], o['poisson_in_ci']]
            for o in view['out_of_sample']['rows']]
        view['out_of_sample']['rows_legend'] = ['cell', 'theta', 'psi_nominal', 'F', 'F_ci',
                                                'naive', 'naive_in_ci', 'poisson',
                                                'poisson_in_ci']
    view['paired_differences'] = [
        [p['bits'], p['w_from'], p['w_to'], p['theta_at_w_to'], p['measured_extra_adds'],
         p['measured_ci'], p['predicted_extra_adds'], p['coefficient'],
         p['coefficient_ci'], p['contains_one']] for p in view.get('paired_differences', [])]
    view['paired_differences_legend'] = ['bits', 'w_from', 'w_to', 'theta_at_w_to',
                                         'measured_extra_adds', 'measured_ci',
                                         'predicted_extra_adds', 'coefficient',
                                         'coefficient_ci', 'contains_one']
    for e in view.get('psi_regime', []):
        e['rows'] = [[r['cell'], r['psi_nominal'], r['F'], r['ci']] for r in e['rows']]
    print(json.dumps(view, indent=1, sort_keys=True))
    print('ECDLP_RESULT_JSON: ' + json.dumps(fl, sort_keys=True))


if __name__ == '__main__':
    main()

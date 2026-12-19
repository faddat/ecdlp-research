#!/usr/bin/env python3
"""T-1718 verifier. Stdlib only, deterministic, no network.
Re-certifies both instance sets, re-checks every recovered scalar, recomputes every
cell statistic, the cluster-bootstrap CIs and the chi-squared verdict between
  law A : sqrt(pi/4)*sqrt(1+x)      (merge-loss law)
  law B : 0.9281 + 0.2765*x         (S-02133 linear fit)
from the raw run records. ok is computed from the checks, never hard-coded.
"""
import json, math, base64, zlib, os, sys, random

# ---------- arithmetic ----------
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def isqrt(n):
    x = int(n ** 0.5) + 2
    while x*x > n: x -= 1
    return x

def curve_ops(p, a):
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q
        if x1 == x2:
            if (y1+y2) % p == 0: return None
            lam = (3*x1*x1 + a) % p * pow(2*y1 % p, -1, p) % p
        else:
            lam = (y2-y1) % p * pow((x2-x1) % p, -1, p) % p
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1-x3) - y1) % p)
    def mul(k, P):
        R = None
        while k:
            if k & 1: R = add(R, P)
            P = add(P, P); k >>= 1
        return R
    return add, mul

def certify(inst, cm, checks):
    """Certify one instance; appends boolean checks."""
    p, b, r = inst['p'], inst['b'], inst['r']
    a = inst.get('a', 0)
    add, mul = curve_ops(p, a)
    P = (inst['Px'], inst['Py']); Q = (inst['Qx'], inst['Qy'])
    checks.append(is_prime(p))
    checks.append(is_prime(r))
    checks.append((4*pow(a,3,p) + 27*b*b) % p != 0)
    checks.append((P[1]*P[1] - P[0]**3 - a*P[0] - b) % p == 0)
    checks.append((Q[1]*Q[1] - Q[0]**3 - a*Q[0] - b) % p == 0)
    checks.append(mul(r, P) is None)
    checks.append(abs(r - (p+1)) <= 2*isqrt(p) + 1)
    checks.append(r > 4*isqrt(p))
    checks.append(p.bit_length() == 44 and r.bit_length() == 44)
    checks.append(mul(inst['n'], P) == Q)
    if cm:
        beta, lam = inst['beta'], inst['lam']
        checks.append(a == 0 and p % 3 == 1)
        checks.append(pow(beta, 3, p) == 1 and beta != 1)
        checks.append((lam*lam + lam + 1) % r == 0)
        checks.append(mul(lam, P) == (beta * P[0] % p, P[1]))

# ---------- bootstrap ----------
def boot_mean(per_curve, B, seed):
    """Cluster bootstrap over curves: resample curves, ratio of sums."""
    keys = sorted(per_curve)
    rng = random.Random(seed)
    tot = sum(v[0] for v in per_curve.values()); cnt = sum(v[1] for v in per_curve.values())
    point = tot / cnt
    out = []
    for _ in range(B):
        s = c = 0.0
        for _ in range(len(keys)):
            k = keys[rng.randrange(len(keys))]
            s += per_curve[k][0]; c += per_curve[k][1]
        out.append(s / c)
    out.sort()
    return point, out[int(0.025*B)], out[int(0.975*B)]

# ---------- load ----------
def load(paths=None):
    here = os.path.dirname(os.path.abspath(__file__))
    blob = os.path.join(here, 'data.b64')
    if paths is None and os.path.exists(blob):
        d = json.loads(zlib.decompress(base64.b64decode(open(blob,'rb').read())))
        return d['inst_gen'], d['inst_cm'], d['runs']
    g = json.load(open(paths[0]))['instances']; c = json.load(open(paths[1]))['instances']
    runs = [l.rstrip('\n').split('\t') for l in open(paths[2])]
    return g, c, runs

LAW_A = lambda x: math.sqrt(math.pi/4) * math.sqrt(1 + x)
LAW_B = lambda x: 0.9281 + 0.2765 * x

def main(paths=None):
    gen, cm, runs = load(paths)
    checks = []
    checks.append(len(gen) == 240 and len({(i['p'], i['Qx']) for i in gen}) == 240)
    checks.append(len(cm) == 210)
    for inst in gen: certify(inst, False, checks)
    for inst in cm:  certify(inst, True, checks)
    cert_ok = all(checks)

    # --- per-run checks and per-cell aggregation ---
    cells = {}
    scalar_bad = 0; censored = 0
    nmap = {('g', i): d['n'] for i, d in enumerate(gen)}
    nmap.update({('c', i): d['n'] for i, d in enumerate(cm)})
    for t in runs:
        tag, A, em, J, DB, capm, idx, curve, okflag, r = (
            t[0], int(t[1]), int(t[2]), int(t[3]), int(t[4]), int(t[5]), int(t[6]), int(t[7]),
            int(t[8]), int(t[9]))
        solved, k, adds, dps, esc, capped, restarts, degen = (int(v) for v in t[10:18])
        lags = [int(v) for v in t[18:33]]
        planted = nmap[('g' if A == 2 else 'c', idx)]
        good = (solved == 1 and k == planted)
        checks.append(good == bool(okflag))
        if not good: scalar_bad += 1
        if solved != 1: censored += 1
        key = (tag, A, em, J, DB, capm)
        C = cells.setdefault(key, {'runs': 0, 'cost': {}, 'capped': 0, 'esc': 0, 'dps': 0,
                                   'cens': 0, 'degen': 0, 'lag2': 0, 'restarts': 0})
        C['runs'] += 1
        pc = C['cost'].setdefault(curve, [0.0, 0])
        pc[0] += adds / math.sqrt(r); pc[1] += 1
        C['capped'] += capped; C['esc'] += esc; C['dps'] += dps; C['degen'] += degen
        C['restarts'] += restarts; C['lag2'] += lags[0]
        if solved != 1: C['cens'] += 1

    out = {'task': 'T-1718', 'checks_run': len(checks)}
    B = 4000
    rows = []
    for key in sorted(cells):
        tag, A, em, J, DB, capm = key
        C = cells[key]
        x = (1 << DB) / (A * J)
        pt, lo, hi = boot_mean(C['cost'], B, 1718 + J + DB + em*7 + A*13 + (0 if tag=='main' else 101))
        rows.append({'tag': tag, 'A': A, 'escape': 'point' if em == 0 else 'random',
                     'J': J, 'DB': DB, 'capmult': capm, 'x': round(x, 4), 'runs': C['runs'],
                     'cost': round(pt, 4), 'lo': round(lo, 4), 'hi': round(hi, 4),
                     'esc_per_trail': round(C['esc']/max(C['dps'],1), 3),
                     'capped': C['capped'], 'censored': C['cens'], 'degen': C['degen'],
                     'law_A': round(LAW_A(x), 4), 'law_B': round(LAW_B(x), 4)})
    out['cells'] = rows

    # --- chi-squared on the six main random-escape negation cells ---
    rnd = [r0 for r0 in rows if r0['tag'] == 'main' and r0['A'] == 2 and r0['escape'] == 'random']
    chi = {}
    for name, law in (('A', LAW_A), ('B', LAW_B)):
        s = 0.0
        for r0 in rnd:
            se = (r0['hi'] - r0['lo']) / 3.92
            if se > 0: s += (r0['cost'] - law(r0['x']))**2 / se**2
        chi['chi2_law_' + name] = round(s, 3)
    chi['df'] = len(rnd)
    chi['verdict'] = ('law_A' if chi['chi2_law_A'] < chi['chi2_law_B'] else 'law_B')
    out['chi_squared_random_escape'] = chi

    # --- shape test: cost / sqrt(1+x) must be constant across the random cells, and equal
    #     to the engine's own folded constant measured on the cap-free point-functional cells ---
    shape = []
    for r0 in rnd:
        shape.append({'J': r0['J'], 'DB': r0['DB'], 'x': r0['x'],
                      'cost_over_sqrt_1_plus_x': round(r0['cost']/math.sqrt(1+r0['x']), 4)})
    out['shape_test'] = shape

    pf = [r0 for r0 in rows if r0['tag'] == 'main' and r0['A'] == 2 and r0['escape'] == 'point']
    free = [r0 for r0 in pf if r0['capped'] == 0]
    trap = [r0 for r0 in pf if r0['capped'] > 0]
    costs = [r0['cost'] for r0 in free] or [0.0]
    out['point_escape_flatness'] = {
        'cells_total': len(pf), 'cells_cap_free': len(free), 'cells_cap_bound': len(trap),
        'cap_free_min': round(min(costs), 4), 'cap_free_max': round(max(costs), 4),
        'cap_free_mean': round(sum(costs)/len(costs), 4),
        'cap_free_max_over_min': round(max(costs)/min(costs), 4) if min(costs) else None,
        'cap_free_x_range': [min((r0['x'] for r0 in free), default=None),
                             max((r0['x'] for r0 in free), default=None)],
        'law_A_over_that_x_range': [round(LAW_A(min((r0['x'] for r0 in free), default=0)), 4),
                                    round(LAW_A(max((r0['x'] for r0 in free), default=0)), 4)],
        'cap_bound_cells': [{'J': r0['J'], 'DB': r0['DB'], 'x': r0['x'], 'cost': r0['cost'],
                             'capped': r0['capped'], 'esc_per_trail': r0['esc_per_trail']}
                            for r0 in trap]}

    # --- the folded-birthday constant sqrt(pi/(2A)): the point-functional arm should sit on it
    #     up to one finite-size overhead factor, the same factor for both class sizes ---
    fold = []
    for r0 in rows:
        if r0['tag'] != 'main' or r0['escape'] != 'point' or r0['capped'] != 0: continue
        th = math.sqrt(math.pi / (2 * r0['A']))
        fold.append({'A': r0['A'], 'J': r0['J'], 'DB': r0['DB'], 'x': r0['x'],
                     'cost': r0['cost'], 'theory_sqrt_pi_over_2A': round(th, 4),
                     'overhead': round(r0['cost'] / th, 4)})
    out['folded_constant_test'] = fold
    ov = [q['overhead'] for q in fold]
    out['folded_constant_summary'] = {
        'cells': len(fold), 'overhead_min': min(ov) if ov else None,
        'overhead_max': max(ov) if ov else None,
        'overhead_mean': round(sum(ov)/len(ov), 4) if ov else None}

    # --- law A' : the same shape with the prefactor taken from the point-functional arm,
    #     which is independent data for these cells (no parameter fitted to the random cells) ---
    c0 = out['point_escape_flatness']['cap_free_mean']
    s2 = 0.0
    for r0 in rnd:
        se = (r0['hi'] - r0['lo']) / 3.92
        if se > 0: s2 += (r0['cost'] - c0*math.sqrt(1+r0['x']))**2 / se**2
    out['chi_squared_random_escape']['prefactor_c0_from_point_arm'] = round(c0, 4)
    out['chi_squared_random_escape']['chi2_law_A_prime'] = round(s2, 3)
    vals = [q['cost_over_sqrt_1_plus_x'] for q in out['shape_test']]
    out['shape_test_summary'] = {
        'cells': len(vals), 'min': min(vals) if vals else None, 'max': max(vals) if vals else None,
        'max_over_min': round(max(vals)/min(vals), 4) if vals and min(vals) else None,
        'point_arm_cap_free_constant': round(c0, 4)}

    # --- direct test of the merge-loss mechanism: at equal (J,DB) the two arms must
    #     differ by exactly sqrt(1+x), the share of collisions a random escape destroys ---
    ratios = []
    for r0 in rows:
        if r0['tag'] != 'main' or r0['escape'] != 'random': continue
        for r1 in rows:
            if (r1['tag'] == 'main' and r1['escape'] == 'point' and r1['A'] == r0['A']
                    and r1['J'] == r0['J'] and r1['DB'] == r0['DB']):
                if r1['capped'] == 0 and r0['capped'] == 0:
                    ratios.append({'A': r0['A'], 'J': r0['J'], 'DB': r0['DB'], 'x': r0['x'],
                                   'random_over_point': round(r0['cost']/r1['cost'], 4),
                                   'predicted_sqrt_1_plus_x': round(math.sqrt(1+r0['x']), 4),
                                   'rel_error': round(r0['cost']/r1['cost']/math.sqrt(1+r0['x']) - 1, 4)})
    out['merge_loss_ratio_test'] = ratios

    out['ok'] = bool(cert_ok and all(checks) and scalar_bad == 0 and censored == 0)
    out['instances_general'] = len(gen)
    out['instances_cm'] = len(cm)
    out['runs_total'] = len(runs)
    out['scalar_mismatches'] = scalar_bad
    out['censored_runs'] = censored
    out['capped_total_main'] = sum(r0['capped'] for r0 in rows if r0['tag'] == 'main')

    flat = {'task': out['task'], 'ok': out['ok'], 'checks_run': out['checks_run'],
            'runs_total': out['runs_total'], 'instances_general': out['instances_general'],
            'instances_cm': out['instances_cm'], 'scalar_mismatches': scalar_bad,
            'censored_runs': censored, 'capped_total_main': out['capped_total_main'],
            'chi2_law_A': chi['chi2_law_A'], 'chi2_law_B': chi['chi2_law_B'],
            'chi_df': chi['df'], 'chi_verdict': chi['verdict'],
            'point_cap_free_cells': out['point_escape_flatness']['cells_cap_free'],
            'point_cap_bound_cells': out['point_escape_flatness']['cells_cap_bound'],
            'point_cap_free_max_over_min': out['point_escape_flatness']['cap_free_max_over_min'],
            'point_cap_free_mean': out['point_escape_flatness']['cap_free_mean'],
            'chi2_law_A_prime': out['chi_squared_random_escape']['chi2_law_A_prime'],
            'prefactor_c0_from_point_arm': out['chi_squared_random_escape']['prefactor_c0_from_point_arm'],
            'shape_max_over_min': out['shape_test_summary']['max_over_min'],
            'folded_overhead_mean': out['folded_constant_summary']['overhead_mean'],
            'folded_overhead_min': out['folded_constant_summary']['overhead_min'],
            'folded_overhead_max': out['folded_constant_summary']['overhead_max'],
            'merge_ratio_pairs': len(out['merge_loss_ratio_test']),
            'merge_ratio_max_abs_rel_error':
                (round(max(abs(q['rel_error']) for q in out['merge_loss_ratio_test']), 4)
                 if out['merge_loss_ratio_test'] else None)}
    for r0 in rows:
        if r0['tag'] != 'main': continue
        tagk = 'A%d_%s_J%d_DB%d' % (r0['A'], r0['escape'], r0['J'], r0['DB'])
        flat['cost_' + tagk] = r0['cost']
        flat['escpertrail_' + tagk] = r0['esc_per_trail']
        flat['capped_' + tagk] = r0['capped']
    out['headline'] = flat
    print(json.dumps(out, indent=1))
    print('ECDLP_RESULT_JSON: ' + json.dumps(flat))
    if not out['ok']: raise SystemExit(1)

if __name__ == '__main__':
    main(sys.argv[1:] if len(sys.argv) > 1 else None)

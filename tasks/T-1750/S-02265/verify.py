#!/usr/bin/env python3
"""T-1750 verifier. Stdlib only, deterministic, no network.
Re-certifies the 48- and 52-bit j=0 instance sets, re-checks every recovered scalar, and
recomputes every cell statistic from the raw run records:
  overhead      = cost / sqrt(pi/(2A))            (is the sqrt(pi/12) floor attained?)
  A-ratio       = cost(A=2) / cost(A=6)           (predicted sqrt(3); engine overhead cancels)
  cap ratio     = cost(cap 4000) / cost(cap 250)  (a ratio near 1 means the cell is cap-free)
ok is computed from the checks, never hard-coded.
"""
import json, math, base64, zlib, os, sys, random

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

def ops(p):
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q
        if x1 == x2:
            if (y1+y2) % p == 0: return None
            lam = 3*x1*x1 % p * pow(2*y1 % p, -1, p) % p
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

def certify(inst, bits, checks):
    p, b, r, beta, lam = inst['p'], inst['b'], inst['r'], inst['beta'], inst['lam']
    add, mul = ops(p)
    P = (inst['Px'], inst['Py']); Q = (inst['Qx'], inst['Qy'])
    checks.append(is_prime(p) and p % 3 == 1)
    checks.append(is_prime(r))
    checks.append((27*b*b) % p != 0)
    checks.append((P[1]*P[1] - P[0]**3 - b) % p == 0)
    checks.append((Q[1]*Q[1] - Q[0]**3 - b) % p == 0)
    checks.append(mul(r, P) is None)
    checks.append(abs(r - (p+1)) <= 2*isqrt(p) + 1 and r > 4*isqrt(p))
    checks.append(p.bit_length() == bits and r.bit_length() == bits)
    checks.append(pow(beta, 3, p) == 1 and beta != 1)
    checks.append((lam*lam + lam + 1) % r == 0)
    checks.append(mul(lam, P) == (beta * P[0] % p, P[1]))
    checks.append(mul(inst['n'], P) == Q)

def boot_mean(per_curve, B, seed):
    keys = sorted(per_curve); rng = random.Random(seed)
    point = sum(v[0] for v in per_curve.values()) / sum(v[1] for v in per_curve.values())
    out = []
    for _ in range(B):
        s = c = 0.0
        for _ in range(len(keys)):
            k = keys[rng.randrange(len(keys))]
            s += per_curve[k][0]; c += per_curve[k][1]
        out.append(s / c)
    out.sort()
    return point, out[int(0.025*B)], out[int(0.975*B)]

def load(paths=None):
    here = os.path.dirname(os.path.abspath(__file__))
    blob = os.path.join(here, 'data.b64')
    if paths is None and os.path.exists(blob):
        d = json.loads(zlib.decompress(base64.b64decode(open(blob,'rb').read())))
        return {48: d['inst48'], 52: d['inst52']}, d['runs']
    s = {48: json.load(open(paths[0]))['instances'], 52: json.load(open(paths[1]))['instances']}
    return s, [l.rstrip('\n').split('\t') for l in open(paths[2])]

def main(paths=None):
    SETS, runs = load(paths)
    checks = [len(SETS[48]) >= 200, len(SETS[52]) >= 200]
    for bits in (48, 52):
        for inst in SETS[bits]: certify(inst, bits, checks)
    cells = {}; bad = 0; cens = 0
    for t in runs:
        tag, bits, A, J, DB, capm, idx, curve, okflag, r = (
            t[0], int(t[1]), int(t[2]), int(t[3]), int(t[4]), int(t[5]), int(t[6]),
            int(t[7]), int(t[8]), int(t[9]))
        solved, k, adds, dps, esc, capped, restarts, degen = (int(v) for v in t[10:18])
        planted = SETS[bits][idx]['n']
        good = (solved == 1 and k == planted)
        checks.append(good == bool(okflag))
        if not good: bad += 1
        if solved != 1: cens += 1
        key = (tag, bits, A, J, DB, capm)
        C = cells.setdefault(key, {'runs':0,'cost':{},'capped':0,'esc':0,'dps':0,'cens':0})
        C['runs'] += 1
        pc = C['cost'].setdefault(curve, [0.0, 0]); pc[0] += adds/math.sqrt(r); pc[1] += 1
        C['capped'] += capped; C['esc'] += esc; C['dps'] += dps
        if solved != 1: C['cens'] += 1

    rows = []
    for key in sorted(cells):
        tag, bits, A, J, DB, capm = key
        C = cells[key]
        th = math.sqrt(math.pi / (2*A))
        pt, lo, hi = boot_mean(C['cost'], 4000, 1750 + bits*3 + A*13 + J + DB + (0 if tag=='main' else 77))
        rows.append({'tag': tag, 'bits': bits, 'A': A, 'J': J, 'DB': DB, 'capmult': capm,
                     'x': round((1 << DB)/(A*J), 4), 'runs': C['runs'],
                     'cost': round(pt, 4), 'lo': round(lo, 4), 'hi': round(hi, 4),
                     'theory': round(th, 4), 'overhead': round(pt/th, 4),
                     'overhead_lo': round(lo/th, 4), 'overhead_hi': round(hi/th, 4),
                     'esc_per_trail': round(C['esc']/max(C['dps'],1), 2),
                     'capped': C['capped'], 'censored': C['cens']})
    out = {'task': 'T-1750', 'cells': rows}

    # A-ratio: engine overhead cancels, so the ratio must be sqrt(A6/A2) = sqrt(3)
    ar = []
    for r6 in rows:
        if r6['A'] != 6 or r6['tag'] != 'main': continue
        for r2 in rows:
            if (r2['A'] == 2 and r2['tag'] == 'main' and r2['bits'] == r6['bits']
                    and r2['J'] == r6['J'] and r2['DB'] == r6['DB']):
                ar.append({'bits': r6['bits'], 'J': r6['J'], 'DB': r6['DB'],
                           'cost_A2': r2['cost'], 'cost_A6': r6['cost'],
                           'ratio': round(r2['cost']/r6['cost'], 4),
                           'predicted_sqrt_3': 1.7321,
                           'rel_error': round(r2['cost']/r6['cost']/math.sqrt(3) - 1, 4),
                           'cap_free': r2['capped'] == 0 and r6['capped'] == 0})
    out['A_ratio_test'] = ar

    # cap control
    cc = []
    for r0 in rows:
        if r0['tag'] != 'capctl': continue
        for r1 in rows:
            if (r1['tag'] == 'main' and r1['bits'] == r0['bits'] and r1['A'] == r0['A']
                    and r1['J'] == r0['J'] and r1['DB'] == r0['DB']):
                cc.append({'bits': r0['bits'], 'A': r0['A'], 'J': r0['J'], 'DB': r0['DB'],
                           'cost_cap%d' % r1['capmult']: r1['cost'],
                           'cost_cap%d' % r0['capmult']: r0['cost'],
                           'ratio': round(r1['cost']/r0['cost'], 4),
                           'cap_ratio': r1['capmult'] // r0['capmult'],
                           'capped_events': [r1['capped'], r0['capped']]})
    out['cap_control'] = cc

    # size trend of the overhead, per A, over cap-free main cells
    trend = {}
    for A in (2, 6):
        per = {}
        for r0 in rows:
            if r0['tag'] == 'main' and r0['A'] == A and r0['capped'] == 0:
                per.setdefault(r0['bits'], []).append(r0['overhead'])
        trend['A%d' % A] = {str(b): round(sum(v)/len(v), 4) for b, v in sorted(per.items())}
    trend['published_44bit_A2'] = 1.0825     # mean of 1.1038 and 1.0882 and 0.935/0.8862, S-02241
    trend['published_44bit_A6'] = 1.0595     # mean of 1.0980 and 1.0210, S-02241
    out['overhead_size_trend'] = trend

    out['ok'] = bool(all(checks) and bad == 0 and cens == 0)
    out['runs_total'] = len(runs); out['scalar_mismatches'] = bad; out['censored_runs'] = cens
    out['checks_run'] = len(checks)
    flat = {'task': 'T-1750', 'ok': out['ok'], 'checks_run': out['checks_run'],
            'runs_total': out['runs_total'], 'scalar_mismatches': bad, 'censored_runs': cens,
            'instances_48': len(SETS[48]), 'instances_52': len(SETS[52]),
            'A_ratio_pairs': len(ar),
            'A_ratio_max_abs_rel_error': (round(max(abs(q['rel_error']) for q in ar), 4) if ar else None),
            'theory_sqrt_pi_over_12': round(math.sqrt(math.pi/12), 4),
            'theory_sqrt_pi_over_4': round(math.sqrt(math.pi/4), 4)}
    for r0 in rows:
        k = '%s_%db_A%d_J%d_DB%d_cap%d' % (r0['tag'], r0['bits'], r0['A'], r0['J'], r0['DB'], r0['capmult'])
        flat['cost_' + k] = r0['cost']; flat['overhead_' + k] = r0['overhead']
        flat['capped_' + k] = r0['capped']
    for A in (2, 6):
        for b, v in out['overhead_size_trend']['A%d' % A].items():
            flat['trend_A%s_%s' % (A, b)] = v
    out['headline'] = flat
    print(json.dumps(out, indent=1))
    print('ECDLP_RESULT_JSON: ' + json.dumps(flat))
    if not out['ok']: raise SystemExit(1)

if __name__ == '__main__':
    main(sys.argv[1:] if len(sys.argv) > 1 else None)

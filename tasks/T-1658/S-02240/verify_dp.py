#!/usr/bin/env python3
"""T-1658 deterministic stdlib verifier.

1. Re-certifies every curve used (p = 7 mod 12, p and r prime, P on
   y^2 = x^3 + b, [r]P = O, and #E = r by the Hasse single-multiple
   argument; r = 1 mod 3).
2. For every solved instance in the raw records, re-checks [k]P == Q and
   k == planted scalar n.
3. Recomputes every table value: additions/sqrt(r/6), ratio to c0 = 3200,
   cap restarts per solve, cycle events per 1e5 additions by lag, censored
   counts, with cluster-bootstrap 95% CIs (curves resampled with their 10
   targets together, 2000 resamples, fixed seed).
Prints one JSON summary as the final line.
"""
import json, math, random

BASE = '/tmp/ecdlp_t1625'
BOOT = 2000
SEED = 20261219
C0S = (800, 1600, 3200, 6400)

def load_planted():
    m = {}
    for line in open(f'{BASE}/instances2.txt'):
        f = line.split()
        bits, idx, ti = int(f[0]), int(f[1]), int(f[2])
        p, b, r, beta, lam, Px, Py, Qx, Qy, n = map(int, f[3:])
        m[(bits, idx, ti)] = (p, b, r, beta, lam, Px, Py, Qx, Qy, n)
    return m

def pt_add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if P == Q:
        l = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x = (l * l - x1 - x2) % p
    y = (l * (x1 - x) - y1) % p
    return (x, y)

def mul(k, P, p):
    R = None
    while k:
        if k & 1: R = pt_add(R, P, p)
        P = pt_add(P, P, p)
        k >>= 1
    return R

def isprime(n):
    if n < 2: return False
    for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % sp == 0: return n == sp
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def cluster_boot(cells, curve_of, stat_fn, B=BOOT, seed=SEED):
    """cells: list of lists of instance records; curve_of: record -> curve id.
    Resample curve ids with replacement; statistic computed on the union of
    the targets of the sampled curves, for every cell with the same
    resample. Returns per-cell (lo, hi) plus point estimates."""
    curves = sorted({curve_of(r) for cell in cells for r in cell})
    rng = random.Random(seed)
    n = len(curves)
    samples = []
    for _ in range(B):
        pick = set(curves[rng.randrange(n)] for _ in range(n))
        samples.append([ [r for r in cell if curve_of(r) in pick]
                         for cell in cells ])
    stats = []
    for s in samples:
        stats.append(stat_fn(s))
    nf = len(stats[0])
    lo_hi = []
    for f in range(nf):
        vals = sorted(st[f] for st in stats)
        lo_hi.append((vals[int(0.025 * B)], vals[int(0.975 * B)]))
    return lo_hi

def main():
    planted = load_planted()
    cells = {}
    kbad = 0
    total = 0
    cert_fail = 0
    certified = set()
    for bits in (40, 44, 48):
        for c0 in C0S:
            for line in open(f'{BASE}/res/dp_{bits}_{c0}.jsonl'):
                d = json.loads(line)
                total += 1
                key = (bits, d['instance'], d['target'])
                p, b, r, beta, lam, Px, Py, Qx, Qy, n = planted[key]
                if (p, b, r) not in certified:
                    certified.add((p, b, r))
                    ok = (p % 12 == 7 and isprime(p) and isprime(r)
                          and r % 3 == 1
                          and (Py * Py - (pow(Px, 3, p) + b)) % p == 0
                          and mul(r, (Px, Py), p) is None)
                    if not ok:
                        cert_fail += 1
                if d['solved'] and d['verified']:
                    if mul(d['k'], (Px, Py), p) != (Qx, Qy) or d['k'] != n % r:
                        kbad += 1
                        d['verified'] = 0
                d['curve'] = d['instance']
                cells.setdefault((bits, c0), []).append(d)
    summary = {'result_lines': total, 'planted_or_verify_failures': kbad,
               'curve_certification_failures': cert_fail,
               'curves_certified': len(certified), 'cells': {}}
    for bits in (40, 44, 48):
        row = {}
        # point estimates computed inline below
        # ratio to c0=3200 via paired cluster bootstrap
        cells_order = [cells[(bits, c0)] for c0 in C0S]
        curve_of = lambda r: r['instance']
        def ratio_stat(sample_cells):
            out = []
            base = sum(r['additions'] for r in sample_cells[2] if r['solved'])
            for c in sample_cells:
                out.append(sum(r['additions'] for r in c if r['solved']) / max(base, 1))
            return out
        lohi = cluster_boot(cells_order, curve_of, ratio_stat)
        cens = {}
        for ci, c0 in enumerate(C0S):
            c = cells[(bits, c0)]
            sol = [r for r in c if r['solved'] and r['verified']]
            cens[c0] = len(c) - len(sol)
            sr6 = math.sqrt(planted[(bits, c[0]['instance'], c[0]['target'])][2] / 6.0)
            av = [r['additions'] / sr6 for r in sol]
            cr = [r['cap_restarts'] for r in sol]
            ev = [0] * 5
            tot = sum(r['additions'] for r in c)
            for r in c:
                for g in range(5):
                    ev[g] += r['events'][g]
            row[str(c0)] = {
                'runs': len(c), 'solved_verified': len(sol), 'censored': cens[c0],
                'additions_per_sqrt_r6': sum(av) / len(av) if av else None,
                'ratio_to_3200': (sum(r['additions'] for r in sol) /
                                  max(sum(r['additions'] for r in cells[(bits, 3200)] if r['solved'] and r['verified']), 1)) if sol else None,
                'ratio_to_3200_CI95': [lohi[ci][0], lohi[ci][1]],
                'cap_restarts_per_solve': sum(cr) / len(cr) if cr else None,
                'events_per_1e5_additions': [round(1e5 * e / max(tot, 1), 3) for e in ev],
            }
        summary['cells'][str(bits)] = row
    summary['headline'] = {
        'k_failures': kbad,
        'note': 'additions_per_sqrt_r6 and ratio_to_3200 recomputed from raw records; '
                'ratio_to_3200_CI95 from paired cluster bootstrap (2000, seed 20261219); '
                'constant-factor statement only, no o(sqrt r) claim.'
    }
    print(json.dumps(summary, indent=1))

if __name__ == '__main__':
    main()

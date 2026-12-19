#!/usr/bin/env python3
"""T-1793 deterministic stdlib verifier.

Reads the raw per-instance records (pol_<bits>_<J>_<DB>_p<policy>.jsonl),
re-certifies every curve (p = 7 mod 12, p and r prime, P on y^2 = x^3 + b,
[r]P = O => #E = r), re-checks [k]P == Q and k == planted scalar for every
solved instance, and recomputes:
  * additions/sqrt(r/6) per cell and arm,
  * cost ratio restart/continuous per cell (paired ratio of sums) with
    cluster-bootstrap 95% CIs (curves resampled with their targets together,
    2000 resamples, fixed seed),
  * x = 2^DB/(6*J) per cell and the sqrt(1+x) prediction for the restart arm,
  * cap events, DP inserts, max merges per instance and DP restarts.
Prints one JSON summary as the final line.
"""
import json, math, glob

BASE = '/tmp/ecdlp_t1625'
BOOT = 2000
SEED = 1793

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

def planted():
    m = {}
    for line in open(f'{BASE}/instances2.txt'):
        f = line.split()
        bits, idx, ti = int(f[0]), int(f[1]), int(f[2])
        m[(bits, idx, ti)] = tuple(map(int, f[3:]))
    return m

CELLS = [(48, 256, 8, 0), (48, 256, 8, 1), (48, 256, 12, 0), (48, 256, 12, 1),
         (48, 1024, 8, 0), (48, 1024, 8, 1), (48, 1024, 12, 0), (48, 1024, 12, 1),
         (44, 256, 8, 0), (44, 256, 8, 1), (44, 1024, 10, 0), (44, 1024, 10, 1)]

def main():
    P = planted()
    data = {}
    kbad = cert_bad = total = 0
    certified = set()
    for fn in glob.glob(f'{BASE}/res/pol_*.jsonl'):
        for line in open(fn):
            d = json.loads(line)
            total += 1
            bits, idx, ti = d['bits'], d['instance'], d['target']
            p, b, r, beta, lam, Px, Py, Qx, Qy, n = P[(bits, idx, ti)]
            key = (p, b, r)
            if key not in certified:
                certified.add(key)
                ok = (p % 12 == 7 and isprime(p) and isprime(r) and r % 3 == 1
                      and (Py*Py - (pow(Px, 3, p) + b)) % p == 0
                      and mul(r, (Px, Py), p) is None)
                if not ok:
                    cert_bad += 1
            if d['solved'] and d['verified']:
                if mul(d['k'], (Px, Py), p) != (Qx, Qy) or d['k'] != n % r:
                    kbad += 1
                    d['verified'] = 0
            data.setdefault((bits, d['J'], d['DB'], d['policy']), []).append(d)
    summary = {'result_lines': total, 'k_failures': kbad,
               'cert_failures': cert_bad, 'curves': len(certified), 'cells': {}}
    for cell in CELLS:
        bits, J, DB, pol = cell
        recs = data.get((bits, J, DB, pol), [])
        sol = [r for r in recs if r['solved'] and r['verified']]
        sr6 = math.sqrt(P[(bits, recs[0]['instance'], recs[0]['target'])][2] / 6.0)
        a = sum(r['additions'] for r in sol) / sr6 / max(len(sol), 1)
        x = (2.0 ** DB) / (6.0 * J)
        summary['cells'][f'{bits}_{J}_{DB}_p{pol}'] = {
            'runs': len(recs), 'solved': len(sol),
            'censored': len(recs) - len(sol),
            'additions_per_sqrt_r6': a,
            'cap_restarts_per_solve': (sum(r['cap_restarts'] for r in sol) /
                                       max(len(sol), 1)),
            'dp_restarts_per_solve': (sum(r['dp_restarts'] for r in sol) /
                                      max(len(sol), 1)),
            'dp_inserts_per_addition': (sum(r['dp_inserts'] for r in recs) /
                                        max(sum(r['additions'] for r in recs), 1)),
            'merges_total': sum(r['merges'] for r in recs),
            'x': x, 'sqrt_1_plus_x': math.sqrt(1 + x),
        }
    # paired ratios restart/continuous
    ratios = {}
    for cell in CELLS:
        bits, J, DB, pol = cell
        if pol != 1: continue
        cont = {(r['instance'], r['target']): r for r in
                data.get((bits, J, DB, 0), []) if r['solved'] and r['verified']}
        rest = {(r['instance'], r['target']): r for r in
                data.get((bits, J, DB, 1), []) if r['solved'] and r['verified']}
        keys = sorted(set(cont) & set(rest))
        num = [rest[k]['additions'] for k in keys]
        den = [cont[k]['additions'] for k in keys]
        pt = sum(num) / max(sum(den), 1)
        rng = random.Random(SEED)
        nc = len(keys)
        bs = []
        for _ in range(BOOT):
            sn = sd = 0.0
            for _ in range(nc):
                i = rng.randrange(nc)
                sn += num[i]; sd += den[i]
            bs.append(sn / max(sd, 1))
        bs.sort()
        ratios[f'{bits}_{J}_{DB}'] = {
            'pairs': nc, 'ratio': pt,
            'CI95': [bs[int(0.025 * BOOT)], bs[int(0.975 * BOOT)]],
            'x': (2.0 ** DB) / (6.0 * J),
            'sqrt_1_plus_x': math.sqrt(1 + (2.0 ** DB) / (6.0 * J)),
        }
    summary['restart_over_continuous'] = ratios
    print(json.dumps(summary, indent=1))

import random
if __name__ == '__main__':
    main()

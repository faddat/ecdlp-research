#!/usr/bin/env python3
"""T-1553 revision verifier: recheck all 1200 solved k / [k]P=Q and
recompute every mean, 3000-resample percentile bootstrap CI and per-cell
strict-optimal c in T1553rev_REPORT.md from the per-row data."""
import json, statistics, random

D = json.load(open('t1553_data.json')); S = json.load(open('t1553_ci_summary.json'))
CUR = {c['bits']: c for c in D['curves']}; INST = {(i['bits'], i['idx']): i for i in D['instances']}
H = D['row_header']; R = [dict(zip(H, r)) for r in D['rows']]
SIZES = (40, 44); DP = (8, 12); BS = (2, 4, 8, 16, 40, 0); B = 3000

def add(Pt, Qt, p):
    if Pt is None: return Qt
    if Qt is None: return Pt
    x1, y1 = Pt; x2, y2 = Qt
    if x1 == x2 and (y1 + y2) % p == 0: return None
    lam = ((3*x1*x1) * pow(2*y1, -1, p)) % p if Pt == Qt else ((y2-y1) * pow(x2-x1, -1, p)) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)
def mul(k, P, p):
    R = None
    while k:
        if k & 1: R = add(R, P, p)
        P = add(P, P, p); k >>= 1
    return R

for i in D['instances']:
    c = CUR[i['bits']]; p = c['p']; P = tuple(c['P']); Q = tuple(i['Q'])
    assert (P[1]**2 - (P[0]**3 + c['b'])) % p == 0
    assert (Q[1]**2 - (Q[0]**3 + c['b'])) % p == 0
    assert mul(i['k'], P, p) == Q

assert len(R) == 1200
seen = set()
for r in R:
    assert r['found'] == 1 and r['k'] == INST[(r['bits'], r['idx'])]['k']
    assert (r['bits'], r['idx'], r['dpbits'], r['capmult']) not in seen
    seen.add((r['bits'], r['idx'], r['dpbits'], r['capmult']))

def ci(vals, seed):
    n = len(vals); rr = random.Random(seed); o = []
    for _ in range(B): o.append(sum(vals[rr.randrange(n)] for _ in range(n)) / n)
    o.sort(); return [round(o[int(.025*B)], 4), round(o[int(.975*B)-1], 4)]

for bits in SIZES:
    for dp in DP:
        vals = {}
        for c in BS:
            rs = [x for x in R if x['bits'] == bits and x['dpbits'] == dp and x['capmult'] == c]
            assert len(rs) == 50
            m = {'additions': [x['additions'] for x in rs],
                 'capped_additions': [x['capped_additions'] for x in rs],
                 'waste_frac': [x['capped_additions']/x['additions'] for x in rs],
                 'capped_trails': [x['capped_trails'] for x in rs],
                 'delay': [(x['coll_trail_cur']+x['coll_trail_stored'])/2 for x in rs],
                 'elapsed_s': [x['elapsed_ns']/1e9 for x in rs]}
            vals[c] = m
            rec = S['cells'][f'{bits}|{dp}|{c}']
            for k, v in m.items():
                assert rec[k+'_mean'] == round(statistics.mean(v), 4 if k in ('waste_frac','elapsed_s') else 2)
                seed = 15530000 + bits*100 + dp*10 + c + (100000 if k in ('capped_additions','capped_trails','delay','elapsed_s') else 0)
                assert rec[k+'_ci'] == ci(v, seed)
        opt = min(BS, key=lambda c: statistics.mean(vals[c]['additions']))
        assert S['optimal'][f'{bits}|{dp}']['c_argmin'] == opt

print(json.dumps({'ok': True, 'n_solves': 1200, 'all_k_verified': True, 'cells': 24, 'instances': len(D['instances']),
                  'CIs_recomputed': '6_metrics_x_24_cells_3000_resamples', 'optimal_c': [S['optimal'][k]['c_argmin'] for k in ('40|8','40|12','44|8','44|12')]}, separators=(',', ':')))

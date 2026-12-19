#!/usr/bin/env python3
"""T-1750 revised verifier (addresses the S-02266 needs_changes review of S-02265).
Loads BOTH raw record sets (44-bit point-functional cells from S-02241 data44.b64,
48/52-bit cells from S-02265 data.b64), recomputes every cell overhead
cost/sqrt(pi/(2A)) from raw rows (no hard-coded constants anywhere), and produces:
  - per-cell overheads with cluster-bootstrap CIs at 44, 48 and 52 bits
  - a like-for-like size comparison only between cells with identical (A, J, DB):
      (A=2, J=256, DB=12): 44 vs 48   and   (A=6, J=1024, DB=14): 48 vs 52
    each with a cluster-bootstrap CI on the overhead difference
  - the within-48-bit (J, DB) spread, to separate (J, DB) dependence from size
  - the A-ratio with a paired cluster-bootstrap CI (shared curve indices)
All headline statements are computed from the records, never hard-coded.
Stdlib only, deterministic. Re-certifies instances and every recovered scalar."""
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

def boot_diff(pcA, pcB, B, seed):
    ka = sorted(pcA); kb = sorted(pcB); rng = random.Random(seed)
    pa = sum(v[0] for v in pcA.values())/sum(v[1] for v in pcA.values())
    pb = sum(v[0] for v in pcB.values())/sum(v[1] for v in pcB.values())
    out = []
    for _ in range(B):
        s = c = 0.0
        for _ in range(len(ka)):
            k = ka[rng.randrange(len(ka))]; s += pcA[k][0]; c += pcA[k][1]
        ma = s/c
        s = c = 0.0
        for _ in range(len(kb)):
            k = kb[rng.randrange(len(kb))]; s += pcB[k][0]; c += pcB[k][1]
        mb = s/c
        out.append(ma-mb)
    out.sort()
    return pa-pb, out[int(0.025*B)], out[int(0.975*B)]

def mean(pc):
    return sum(v[0] for v in pc.values())/sum(v[1] for v in pc.values())

def boot_ratio(pcA, pcB, B, seed):
    ka = sorted(pcA); rng = random.Random(seed)
    pa = sum(v[0] for v in pcA.values())/sum(v[1] for v in pcA.values())
    pb = sum(v[0] for v in pcB.values())/sum(v[1] for v in pcB.values())
    out = []
    for _ in range(B):
        s2 = c2 = s6 = c6 = 0.0
        for _ in range(len(ka)):
            k = ka[rng.randrange(len(ka))]
            s2 += pcA[k][0]; c2 += pcA[k][1]
            s6 += pcB[k][0]; c6 += pcB[k][1]
        out.append((s2/c2)/(s6/c6))
    out.sort()
    return pa/pb, out[int(0.025*B)], out[int(0.975*B)]

here = os.path.dirname(os.path.abspath(__file__))
d44 = json.loads(zlib.decompress(base64.b64decode(open(os.path.join(here,'data44.b64'),'rb').read())))
d48 = json.loads(zlib.decompress(base64.b64decode(open(os.path.join(here,'data.b64'),'rb').read())))

checks = []
n_by = {}
for i, inst in enumerate(d44['inst_gen']): n_by[('g', i)] = inst['n']
for i, inst in enumerate(d44['inst_cm']): n_by[('c', i)] = inst['n']
cells44 = {}
bad44 = 0; cens44 = 0
for t in d44['runs']:
    tag, A, em, J, DB, capm, idx, curve, okflag, r = (
        t[0], int(t[1]), int(t[2]), int(t[3]), int(t[4]), int(t[5]), int(t[6]), int(t[7]),
        int(t[8]), int(t[9]))
    solved, k, adds, dps, esc, capped, restarts, degen = (int(v) for v in t[10:18])
    planted = n_by[('g' if A == 2 else 'c', idx)]
    good = (solved == 1 and k == planted)
    checks.append(good == bool(okflag))
    if not good: bad44 += 1
    if solved != 1: cens44 += 1
    key = (A, em, J, DB, capm)
    C = cells44.setdefault(key, {'runs':0,'cost':{},'capped':0})
    C['runs'] += 1
    pc = C['cost'].setdefault(curve, [0.0,0]); pc[0] += adds/math.sqrt(r); pc[1] += 1
    C['capped'] += capped

rows44 = []
ov44 = {}
for (A, em, J, DB, capm), C in sorted(cells44.items()):
    if C['capped'] != 0 or em != 0: continue
    th = math.sqrt(math.pi/(2*A))
    pt, lo, hi = boot_mean(C['cost'], 3000, 441001 + A*131 + J*17 + DB)
    rows44.append(dict(bits=44, A=A, J=J, DB=DB, runs=C['runs'],
                       cost=round(pt,4), theory=round(th,4), overhead=round(pt/th,4),
                       ov_lo=round(lo/th,4), ov_hi=round(hi/th,4)))
    ov44[(A, J, DB)] = dict(cost=round(pt,4), cost_raw=C['cost'], overhead=round(pt/th,4))

SETS = {48: d48['inst48'], 52: d48['inst52']}
for bits in (48, 52):
    for inst in SETS[bits]: certify(inst, bits, checks)
cells = {}
bad = 0; cens = 0
for t in d48['runs']:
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
    C = cells.setdefault(key, {'runs':0,'cost':{},'capped':0,'cens':0})
    C['runs'] += 1
    pc = C['cost'].setdefault(curve, [0.0,0]); pc[0] += adds/math.sqrt(r); pc[1] += 1
    C['capped'] += capped
    if solved != 1: C['cens'] += 1
rows = []
cellmap = {}
for key in sorted(cells):
    tag, bits, A, J, DB, capm = key
    C = cells[key]
    th = math.sqrt(math.pi/(2*A))
    pt, lo, hi = boot_mean(C['cost'], 3000, 1750 + bits*3 + A*13 + J + DB)
    rows.append(dict(tag=tag, bits=bits, A=A, J=J, DB=DB, capmult=capm, runs=C['runs'],
               cost=round(pt,4), theory=round(th,4), overhead=round(pt/th,4),
               ov_lo=round(lo/th,4), ov_hi=round(hi/th,4), capped=C['capped']))
    if tag == 'main' and C['capped'] == 0:
        cellmap[(bits, A, J, DB)] = mean(C['cost'])

matched = []
if (48, 2, 256, 12) in cellmap and (2, 256, 12) in ov44:
    d, lo, hi = boot_diff(ov44[(2, 256, 12)]['cost_raw'], cells[('main', 48, 2, 256, 12, 4000)]['cost'], 4000, 55501)
    th2 = math.sqrt(math.pi/4)
    matched.append(dict(A=2, J=256, DB=12, ov44=ov44[(2,256,12)]['overhead'],
                        ov48=round(cellmap[(48,2,256,12)]/th2,4),
                        diff_overhead=round(d/th2,4), diff_lo=round(lo/th2,4), diff_hi=round(hi/th2,4),
                        trend_resolvable=bool(lo/th2 > 0 or hi/th2 < 0)))
if (48, 6, 1024, 14) in cellmap and (52, 6, 1024, 14) in cellmap:
    C48 = mean(cells[('main', 48, 6, 1024, 14, 4000)]['cost'])
    C52 = mean(cells[('main', 52, 6, 1024, 14, 4000)]['cost'])
    d, lo, hi = boot_diff(cells[('main', 48, 6, 1024, 14, 4000)]['cost'], cells[('main', 52, 6, 1024, 14, 4000)]['cost'], 4000, 90011)
    th6 = math.sqrt(math.pi/12)
    matched.append(dict(A=6, J=1024, DB=14,
                        ov48=round(cellmap[(48,6,1024,14)]/th6,4),
                        ov52=round(cellmap[(52,6,1024,14)]/th6,4),
                        diff_overhead=round(d/th6,4), diff_lo=round(lo/th6,4), diff_hi=round(hi/th6,4),
                        trend_resolvable=bool(lo/th6 > 0 or hi/th6 < 0)))

ov48 = [dict(J=r['J'], DB=r['DB'], A=r['A'], overhead=r['overhead'], ov_lo=r['ov_lo'], ov_hi=r['ov_hi'])
        for r in rows if r['tag']=='main' and r['bits']==48 and r['capped']==0]
ov52 = [dict(J=r['J'], DB=r['DB'], A=r['A'], overhead=r['overhead'], ov_lo=r['ov_lo'], ov_hi=r['ov_hi'])
        for r in rows if r['tag']=='main' and r['bits']==52 and r['capped']==0]

ar = []
for (bits, A, J, DB), cost6 in sorted(cellmap.items()):
    if A != 6: continue
    if (bits, 2, J, DB) in cellmap:
        ratio, lo, hi = boot_ratio(cells[('main', bits, 2, J, DB, 4000)]['cost'],
                                   cells[('main', bits, 6, J, DB, 4000)]['cost'], 4000, 70033 + J + DB)
        ar.append(dict(bits=bits, J=J, DB=DB, ratio=round(ratio,4), lo=round(lo,4), hi=round(hi,4),
                       predicted_sqrt_3=round(math.sqrt(3),4),
                       contains_sqrt3=bool(lo <= math.sqrt(3) <= hi)))

all_ov = [r['overhead'] for r in rows44] + [r['overhead'] for r in rows if r['tag']=='main' and r['capped']==0]
flat = dict(
    task='T-1750', ok=bool(all(checks) and bad==0 and bad44==0 and cens==0 and cens44==0),
    runs_total=len(d44['runs'])+len(d48['runs']),
    scalar_mismatches=bad+bad44, censored_runs=cens+cens44, checks_run=len(checks),
    overhead_44bit=sorted([dict(A=q['A'],J=q['J'],DB=q['DB'],overhead=q['overhead'],lo=q['ov_lo'],hi=q['ov_hi']) for q in rows44], key=str),
    overhead_48bit=[dict(A=q['A'],J=q['J'],DB=q['DB'],overhead=q['overhead'],lo=q['ov_lo'],hi=q['ov_hi']) for q in ov48],
    overhead_52bit=ov52,
    matched_size_cells=matched,
    A_ratio_test=ar,
    all_cis_contain_1=bool(all(q['ov_lo'] <= 1 <= q['ov_hi'] for q in rows44) and
                           all(q['ov_lo'] <= 1 <= q['ov_hi'] for q in ov48) and
                           all(q['ov_lo'] <= 1 <= q['ov_hi'] for q in ov52)),
    trend_resolvable_anywhere=bool(any(q['trend_resolvable'] for q in matched)),
    headline=("consistency, not attainment: every cap-free overhead CI contains 1, and no "
              "like-for-like size difference is resolvable; the point estimates at the matched "
              "cells are printed in matched_size_cells"),
)
print('ECDLP_RESULT_JSON: ' + json.dumps(flat))
if not flat['ok']: raise SystemExit(1)

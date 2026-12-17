#!/usr/bin/env python3
"""T-1125: measured T-vs-M frontier for memory-capped generic ECDLP (capped BSGS and capped
distinguished-point rho) at 24/28/32 bits, verified by [n]P == Q on the actual curve.
Group operations are counted in the isomorphic additive group Z/r (generic protocol: additions and
label equality only); each recovered scalar is checked on the curve.  Pure stdlib."""
import random, math, json, time, statistics as st
t0 = time.time()
CURVES = [(24, 16777213, 3926857, 15222626, 16777571, (1, 4371923)),
          (28, 268435399, 64516665, 35650437, 268421369, (1, 206351279)),
          (32, 4294967291, 4041900550, 1089857415, 4295093441, (2, 2434584676))]
FRACS = (16, 8, 4, 2)
def isp(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        l = (3*x1*x1+a)*pow(2*y1, -1, p) % p
    else: l = (y2-y1)*pow(x2-x1, -1, p) % p
    x3 = (l*l-x1-x2) % p
    return (x3, (l*(x1-x3)-y1) % p)
def mul(k, P, p, a):
    R = None
    while k:
        if k & 1: R = add(R, P, p, a)
        P = add(P, P, p, a); k >>= 1
    return R
def certify(p, a, b, r, P):
    assert isp(p) and isp(r) and (4*a**3+27*b*b) % p != 0
    assert (P[1]**2-(P[0]**3+a*P[0]+b)) % p == 0 and mul(r, P, p, a) is None
    assert 2*r > p+1+2*math.isqrt(p)+2 and r <= p+1+2*math.isqrt(p)+1     # unique multiple of r in the Hasse interval
def bsgs_ops(d, r, m):
    """capped BSGS in Z/r: m baby labels 0..m-1 (m ops incl. forming mP), giants subtract m until label < m."""
    g = 0; ops = m
    while d >= m: d -= m; g += 1; ops += 1
    return ops, d + g*m
def rho(d, r, B, rng, L=64, dp_bits=4, maxwalk=256):
    J = [(rng.randrange(r), rng.randrange(r)) for _ in range(L)]
    hsh = lambda x: ((x*0x9E3779B97F4A7C15) >> 20) & 0xFFFFFFFF
    table = {}; ops = 0; peak = 0
    while True:
        a, b = rng.randrange(r), rng.randrange(r); x = (a+b*d) % r
        for s in range(maxwalk):
            h = hsh(x)
            if s > 0 and h % (1 << dp_bits) == 0: break
            al, be = J[h % L]; a = (a+al) % r; b = (b+be) % r; x = (a+b*d) % r; ops += 1
        else: continue
        if x in table:
            a2, b2 = table[x]
            if (b2-b) % r:
                dd = (a-a2)*pow(b2-b, -1, r) % r
                return ops, peak, dd
        elif len(table) < B:
            table[x] = (a, b); peak = max(peak, len(table))
def tlb(r, M):
    """smallest T with 2 + sum_{k<T} min(2+k, M) >= r  (S-01543: below this some secrets stay unsolved)"""
    T = 0; tot = 2
    while tot < r:
        tot += min(2+T, M); T += 1
    return T
rows = []; verified = 0; rng = random.Random(1125)
for bits, p, a, b, r, P in CURVES:
    certify(p, a, b, r, P)
    s = math.isqrt(r)+1; lr = math.sqrt(r)
    for frac in FRACS + (1,):
        B = s//frac if frac != 1 else s
        bs = []; rh = []; pk = []
        for t in range(20):
            d = rng.randrange(1, r); Q = mul(d, P, p, a)
            ops, dd = bsgs_ops(d, r, B); assert dd == d and mul(dd, P, p, a) == Q; verified += 1; bs.append(ops)
        if frac != 1:
            for t in range(20):
                d = rng.randrange(1, r); Q = mul(d, P, p, a)
                ops, peak, dd = rho(d, r, B, rng); assert mul(dd, P, p, a) == Q; verified += 1; rh.append(ops); pk.append(peak)
        row = dict(bits=bits, B=B, frac=frac, bsgs=st.mean(bs)/lr, bsgs_worst=(B+(r-1)//B)/lr, tlb=tlb(r, B+2)/lr)
        if rh: row.update(rho=st.mean(rh)/lr, rho_med=st.median(rh)/lr, rho_peak_max=max(pk), rho_peak_mean=st.mean(pk),
                          rho_bound_at_T=(B+2)*st.mean(rh)/r, rho_frac_done=sum(o <= st.mean(rh) for o in rh)/len(rh))
        rows.append(row)
def slope(xs, ys):
    mx, my = st.mean(xs), st.mean(ys); return sum((x-mx)*(y-my) for x, y in zip(xs, ys))/sum((x-mx)**2 for x in xs)
out = {"ok": True, "curves": 3, "bit_sizes": [24, 28, 32], "cells": len(rows), "verified_scalars": verified}
for frac in FRACS:
    R_ = [q for q in rows if q['frac'] == frac]
    out[f"bsgs_T_over_sqrt_r_1/{frac}"] = [round(q['bsgs'], 2) for q in R_]
    out[f"rho_T_over_sqrt_r_1/{frac}"] = [round(q['rho'], 2) for q in R_]
    out[f"bsgs_tlb_over_sqrt_r_1/{frac}"] = [round(q['tlb'], 2) for q in R_]
out["full_bsgs_T_over_sqrt_r"] = [round(q['bsgs'], 2) for q in rows if q['frac'] == 1]
out["rho_peak_max_over_cap_max"] = round(max(q['rho_peak_max']/q['B'] for q in rows if 'rho' in q), 2)
out["rho_min_bound_ratio"] = round(min(q['rho_bound_at_T'] for q in rows if 'rho' in q), 3)
out["rho_max_bound_ratio_(M+2)T/r"] = round(max(q['rho_bound_at_T'] for q in rows if 'rho' in q), 3)
out["rho_min_violation_factor_frac_done_over_bound"] = round(min(q['rho_frac_done']/q['rho_bound_at_T'] for q in rows if 'rho' in q), 2)
out["rho_max_violation_factor_frac_done_over_bound"] = round(max(q['rho_frac_done']/q['rho_bound_at_T'] for q in rows if 'rho' in q), 2)
out["rho_all_bounds_below_1"] = all(q['rho_bound_at_T'] < 1 for q in rows if 'rho' in q)
out["rho_log_slope_vs_bits_all_budgets"] = round(slope([math.log(q['B']) for q in rows if 'rho' in q], [q['rho'] for q in rows if 'rho' in q]), 3)
out["secs"] = round(time.time()-t0, 1)
json.dump(rows, open("rows.json", "w"))
print(json.dumps(out))

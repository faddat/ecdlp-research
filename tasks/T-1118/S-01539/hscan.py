#!/usr/bin/env python3
"""T-1118: dense H-scan of eta(B_H) for small-x factor bases on prime-order curves.
Curves are re-certified here (p, r prime, G on curve, [r]G=O, Hasse uniqueness).
E_+ from cyclic FFT multiplicities rounded to integers (gap asserted), integer
bincount cross-check for N <= 1200, Parseval checked per cell. Matched random
negation-symmetric controls (same N, one per cell, fixed seed)."""
import numpy as np, math, json, random, time
t0 = time.time()
CURVES = [  # p, a, b, r, Gx, Gy   (y^2 = x^3 + a x + b, |E| = r prime, p = 7 mod 12)
 (3967,0,3526,4093,1,1558),(3967,1381,14,4051,3,1927),(3967,2776,1738,3911,3,214),
 (15739,0,14310,15649,2,214),(15739,6050,53,15919,2,11084),(15739,10525,974,15731,1,4747),
 (65203,0,39716,65707,1,63658),(65203,10666,56391,65323,2,48060),
 (262027,0,122550,263047,3,150168),(262027,14798,49415,262153,1,219688)]
NTH = 22

def is_prime(n):
    if n < 2: return False
    i = 2
    while i*i <= n:
        if n % i == 0: return False
        i += 1
    return True

def add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        l = (3*x1*x1+a)*pow(2*y1, -1, p) % p
    else:
        l = (y2-y1)*pow(x2-x1, -1, p) % p
    x3 = (l*l-x1-x2) % p
    return (x3, (l*(x1-x3)-y1) % p)

def mul(k, P, p, a):
    R = None
    while k:
        if k & 1: R = add(R, P, p, a)
        P = add(P, P, p, a); k >>= 1
    return R

def energy(S, r, check):
    ind = np.zeros(r); ind[S] = 1.0
    F = np.fft.rfft(ind)
    c = np.fft.irfft(F*F, n=r)
    ci = np.rint(c)
    gap = float(np.max(np.abs(c-ci)))
    assert gap < 1e-6 and int(ci.sum()) == len(S)**2
    E = int((ci.astype(np.int64)**2).sum())
    if check:
        cb = np.bincount(((S[:, None]+S[None, :]) % r).ravel(), minlength=r)
        assert int((cb.astype(np.int64)**2).sum()) == E
    Fa = np.abs(np.fft.fft(ind))
    N = len(S)
    pars = float((Fa[1:]**2).sum())/(N*(r-N))
    assert abs(pars-1) < 1e-9
    return E, gap, Fa[1:].max()

rng = random.Random(20260101)
rows = []; maxgap = 0.0; xchk = 0; fam = {'gen': [], 'j0': []}
for (p, a, b, r, gx, gy) in CURVES:
    assert is_prime(p) and is_prime(r) and (4*pow(a, 3, p)+27*b*b) % p != 0
    assert (gy*gy-(gx**3+a*gx+b)) % p == 0 and mul(r, (gx, gy), p, a) is None
    s = math.isqrt(p); assert abs(p+1-r) <= 2*s+1 and 4*s+2 < r
    G = (gx, gy); tab = {}; R = G
    for k in range(1, (r-1)//2+1):
        tab[R[0]] = (k, R[1]); R = add(R, G, p, a)
    e = (p+1)//4
    pts = []  # (x, log) for both points over x
    for x in range(p):
        if x not in tab: continue
        k, y = tab[x]
        pts.append((x, k)); pts.append((x, r-k))
    xs = np.array([q[0] for q in pts]); ls = np.array([q[1] for q in pts], dtype=np.int64)
    lo, hi = math.log(p**0.5), math.log(p**0.75)
    Hs = sorted({int(round(math.exp(lo+(hi-lo)*i/(NTH-1)))) for i in range(NTH)})
    for H in Hs:
        S = np.unique(ls[xs < H]); N = len(S)
        assert set(((r-S) % r).tolist()) == set(S.tolist())
        E, gap, M = energy(S, r, N <= 1200)
        xchk += N <= 1200; maxgap = max(maxgap, gap)
        base = N**4/r
        eta = (E-(3*N*N-3*N))/base
        # matched random symmetric control
        A = rng.sample(range(1, (r-1)//2+1), N//2)
        Sc = np.array(sorted(A+[r-x for x in A]), dtype=np.int64)
        Ec, _, _ = energy(Sc, r, False); Nc = len(Sc)
        etac = (Ec-(3*Nc*Nc-3*Nc))/(Nc**4/r)
        rows.append(dict(p=p, a0=(a == 0), r=r, H=H, N=N, rho=N/r, gate=base/(3*N*N-3*N),
                         eta=eta, dN=(1-eta)*N, etac=etac, dNc=(1-etac)*Nc))
def fit(xs_, ys_):
    x = np.array(xs_); y = np.array(ys_); A = np.vstack([x, np.ones(len(x))]).T
    co, *_ = np.linalg.lstsq(A, y, rcond=None); res = y-A@co
    return co, float(np.sqrt((res**2).mean()))
out = {"ok": True, "curves": len(CURVES), "bit_sizes": sorted({c[0].bit_length() for c in CURVES}),
       "cells": len(rows), "min_thresholds_per_curve": min(sum(1 for r_ in rows if (r_['p'], r_['r']) == (c[0], c[3])) for c in CURVES),
       "int_crosschecks": xchk, "max_round_gap_lt_1e-6": maxgap < 1e-6}
# crossover: gate = N^4/r / trivial = 1  <=> N ~ sqrt(3r)
for name, sel in (('gen', lambda q: not q['a0']), ('j0', lambda q: q['a0']), ('all', lambda q: True)):
    R_ = [q for q in rows if sel(q)]
    for key in ('dN', 'dNc'):
        co, rm = fit([q['rho'] for q in R_], [q[key] for q in R_])
        out[f"fit_{key}_vs_rho_{name}"] = [round(co[0], 2), round(co[1], 3), round(rm, 3)]
        co2, rm2 = fit([q['N'] for q in R_], [q[key] for q in R_])
        out[f"fit_{key}_vs_N_{name}"] = [round(co2[0], 5), round(co2[1], 3), round(rm2, 3)]
# median dN by rho bin
bins = [(0, .01), (.01, .03), (.03, .1), (.1, .3), (.3, .6)]
out["median_dN_by_rho_bin"] = {f"{lo}-{hi}": [round(float(np.median([q['dN'] for q in rows if lo <= q['rho'] < hi])), 2),
        round(float(np.median([q['dNc'] for q in rows if lo <= q['rho'] < hi])), 2),
        sum(1 for q in rows if lo <= q['rho'] < hi)] for lo, hi in bins if any(lo <= q['rho'] < hi for q in rows)}
pd = {}
for lo, hi in bins:
    d = [q['dN']-q['dNc'] for q in rows if lo <= q['rho'] < hi]
    if len(d) > 1:
        pd[f"{lo}-{hi}"] = [round(float(np.mean(d)), 2), round(float(np.std(d, ddof=1)/math.sqrt(len(d))), 2), len(d)]
out["paired_mean_dN_minus_dNc_se_n_by_rho_bin"] = pd
cr = {}
for c in CURVES:
    g = [q for q in rows if q['r'] == c[3] and q['p'] == c[0] and q['a0'] == (c[1] == 0) and q['gate'] >= 1]
    cr[f"{c[0]}/{c[1] == 0}/{c[3]}"] = round(min(q['N'] for q in g)/math.sqrt(c[3]), 2) if g else None
out["first_N_over_sqrt_r_with_gate_ge_1"] = sorted({v for v in cr.values() if v})
out["gate_cross_N_over_sqrt_r_at_gate1"] = round(math.sqrt(3), 3)
out["max_abs_eta_minus_etac"] = round(max(abs(q['eta']-q['etac']) for q in rows), 3)
out["secs"] = round(time.time()-t0, 1)
json.dump(rows, open('rows.json', 'w'))
print(json.dumps(out))

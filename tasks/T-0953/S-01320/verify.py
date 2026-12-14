import json, math, time
import analyze
t0 = time.time()
R = json.load(open("results.json")); A = json.load(open("analysis.json"))
def add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1] + Q[1]) % p == 0: return None
        l = 3 * P[0] * P[0] * pow(2 * P[1], -1, p) % p
    else: l = (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
    x = (l * l - P[0] - Q[0]) % p; return (x, (l * (P[0] - x) - P[1]) % p)
def mul(k, P, p):
    R_ = None
    while k:
        if k & 1: R_ = add(R_, P, p)
        P = add(P, P, p); k >>= 1
    return R_
isp = lambda n: n > 1 and all(pow(a, n - 1, n) == 1 for a in (2, 3, 5, 7, 11, 13) if a % n)
for c in R['curves']:
    p, b, r, P, beta, lam = c['p'], c['b'], c['r'], tuple(c['P']), c['beta'], c['lam']
    assert isp(p) and isp(r) and (P[1] ** 2 - P[0] ** 3 - b) % p == 0 and mul(r, P, p) is None
    assert (lam * lam + lam + 1) % r == 0 and pow(beta, 3, p) == 1 and beta != 1 and mul(lam, P, p) == (beta * P[0] % p, P[1])   # phi = [lambda]
hits = tot = 0
for res in R['results']:
    c = R['curves'][res['curve']]; p, P = c['p'], tuple(c['P'])
    for tr in res['trials']:
        tot += 1
        if tr['m'] >= 0:
            Q = mul(tr['n'], P, p); assert mul(tr['rec'], P, p) == Q and tr['ver'] == 1; hits += 1
assert tot == 480
B = analyze.build(R)
for k, v in B.items():
    assert abs(v['tau'] - A[k]['tau']) < 1e-9 and [r_[1] for r_ in v['rows']] == [r_[1] for r_ in A[k]['rows']], k
print(json.dumps({"ok": True, "trials": tot, "hits_verified": hits, "curves": len(R['curves']), "cells": len(B),
                  "tau_36_s256": round(B['36,256,1']['tau'], 3), "hit_36_s256_x8": B['36,256,1']['rows'][-1][3]}))
assert time.time() - t0 < 110

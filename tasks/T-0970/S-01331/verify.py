import os, sys, json, math, random, time
try: _d = os.path.dirname(os.path.abspath(__file__))
except NameError: _d = os.getcwd()
if _d not in sys.path: sys.path.insert(0, _d)
try: os.chdir(_d)
except OSError: pass
import analyze
t0 = time.time(); R = analyze.load(); cs = R['curves']
def isp(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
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
for c in cs:  # 1. certify the three curves (prime order, j=0, pseudo-Mersenne p)
    p, b, r, P = c['p'], c['b'], c['r'], tuple(c['P'])
    assert p % 3 == 1 and isp(p) and isp(r) and abs(p + 1 - r) <= 2 * math.isqrt(p) + 1 and (1 << c['bits']) - p < 4000
    assert (P[1] ** 2 - P[0] ** 3 - b) % p == 0 and mul(r, P, p) is None and mul(1, P, p) is not None
# 2. every stored solve: recovered scalar equals the secret mod r and lies in the interval; no false collisions
cnt = {}
for w in R['rows']:
    c = cs[w['curve']]; r = c['r']; cnt[(w['curve'], w['logw'], w['v'])] = cnt.get((w['curve'], w['logw'], w['v']), 0) + 1
    if w['v'] == 0: assert 0 <= w['n'] < 2 ** w['logw']
    if w['v'] == 1: assert -2 ** (w['logw'] - 1) <= w['n'] < 2 ** (w['logw'] - 1)
    if w['ver']: assert w['rec'] == w['n'] % r and not w['cens']
    assert w['bad'] == 0
assert len(cnt) == 3 * 4 * 2 + 3 and min(cnt.values()) >= 100
# 3. independent pure-Python classical tame/wild kangaroo (fresh code) at w = 2^20 on the 40-bit curve
c = cs[0]; p, r, P = c['p'], c['r'], tuple(c['P']); logw = 20; w = 1 << logw; s = 13
J = []; cur = P
for i in range(s): J.append((1 << i, cur)); cur = add(cur, cur, p)
def solve(n, rng):
    Q = mul(n, P, p); dpm = 63
    def run(X, c0, kind, seen, tag):
        for _ in range(200000):
            j = (X[0] * 0x9E3779B97F4A7C15 >> 40) % s; X = add(X, J[j][1], p); c0 += J[j][0]
            if X[0] & dpm == 0:
                if X[0] in seen and seen[X[0]][0] != kind: return seen[X[0]][1], c0, X
                seen[X[0]] = (kind, c0)
        return None
    seen = {}; ts = []; 
    t = [w + rng.randrange(3000), None]; t[1] = mul(t[0], P, p); wv = [rng.randrange(3000), None]; wv[1] = add(Q, mul(wv[0], P, p), p)
    kg = [[t[1], t[0], 0], [wv[1], wv[0], 1]]
    for step in range(400000):
        for g in kg:
            j = (g[0][0] * 0x9E3779B97F4A7C15 >> 40) % s; g[0] = add(g[0], J[j][1], p); g[1] += J[j][0]
            if g[0][0] & dpm == 0:
                o = seen.get(g[0][0])
                if o and o[0] != g[2]:
                    ct, cw = (g[1], o[1]) if g[2] == 0 else (o[1], g[1]); k = ct - cw
                    if 0 <= k < w and mul(k, P, p) == Q: return k
                seen[g[0][0]] = (g[2], g[1])
    return None
rng = random.Random(5); live = 0
for _ in range(10):
    n = rng.randrange(w); k = solve(n, rng)
    if k == n: live += 1
assert live >= 8, live
# 4. recompute statistics and check structural claims
A = analyze.build(R, B=50); C = A['cells']
assert all(v['verified'] == v['n'] >= 100 and v['bad'] == 0 for v in C.values())
for ci in range(3):
    assert 1.0 < C[f"{ci},0,plain_rho"]['c'] < 2.0
    for lw in (20, 24, 28, 32):
        assert 1.2 < C[f"{ci},{lw},kangaroo_tame_wild"]['c'] < 4.5 and 1.0 < C[f"{ci},{lw},gs_symmetric_negation"]['c'] < 3.5
assert all(0.3 < v['slope'] < 0.7 for v in A['fits'].values())
print(json.dumps({"ok": True, "curves": len(cs), "rows": len(R['rows']), "cells": len(C), "live_python_solves": live, "kang_c_mean": round(sum(C[f"{ci},{lw},kangaroo_tame_wild"]['c'] for ci in range(3) for lw in (20, 24, 28, 32)) / 12, 3), "seconds": round(time.time() - t0, 1)}))
assert time.time() - t0 < 100

import os, sys, json, math, random, time, itertools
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
assert len(cs) == 10
for c in cs:  # 1. certify the ten curves (two per size m+1, order r > 2^m)
    p, b, r, P = c['p'], c['b'], c['r'], tuple(c['P']); m = c['bits'] - 1
    assert p % 3 == 1 and isp(p) and isp(r) and abs(p + 1 - r) <= 2 * math.isqrt(p) + 1 and r > 2 ** m
    assert (P[1] ** 2 - P[0] ** 3 - b) % p == 0 and mul(r, P, p) is None and mul(1, P, p) is not None
# 2. every stored solve: weight, range, recovered scalar, exact operation counts from the closed formulas
nham = 0; cnt = {}
for w in R['rows']:
    c = cs[w['curve']]; m = c['bits'] - 1; cnt[(w['curve'], w['h'])] = cnt.get((w['curve'], w['h']), 0) + 1
    assert w['ver'] == 1 and w['rec'] == w['n'] and not w.get('cens', 0) and (w['h'] < 0 or w['n'] < 2 ** m)
    if w['h'] >= 0:
        nham += 1; assert bin(w['n']).count('1') == w['h'] and w['formula_ok'] == 1
        assert (w['adds_full'], w['lookups'], w['inserts'], w['peak']) == analyze.formula(m, w['h']) and 0 < w['adds_hit'] <= w['adds_full']
assert len(cnt) == 10 * 9 and min(cnt.values()) >= 40 and nham == 10 * 8 * 40
# 3. independent pure-Python split-and-match (fresh code, exhaustive over weight splits) on the 25-bit curve
c = cs[0]; p, r, P = c['p'], c['r'], tuple(c['P']); m = 24; N = 12; M = [P]
for i in range(1, m): M.append(add(M[-1], M[-1], p))
def pts(positions):
    X = None
    for i in positions: X = add(X, M[i], p)
    return X
rng = random.Random(3); live = 0
for t in range(5):
    h = 3 + t % 3; bits = rng.sample(range(m), h); n = sum(1 << i for i in bits); Q = mul(n, P, p); found = None
    for a in range(h + 1):
        if a > N or h - a > N: continue
        tab = {pts(sub): sub for sub in itertools.combinations(range(N), a)}
        for sub in itertools.combinations(range(N, m), h - a):
            X = pts(sub); T = add(Q, (X[0], (p - X[1]) % p) if X else None, p)
            if T in tab: found = sum(1 << i for i in tab[T]) + sum(1 << i for i in sub)
        if found is not None: break
    if found == n and mul(found, P, p) == Q: live += 1
assert live == 5, live
# 4. recompute statistics and check structural claims
A = analyze.build(R, B=40)
assert all(v['verified'] == v['n'] == 40 and v['formula_mismatch'] == 0 for v in A['cells'].values())
for m_ in (24, 28, 32, 36, 40):
    hs = [v['h_star_full'] for v in A['crossover'].values() if v['m'] == m_]; assert 4 <= min(hs) <= max(hs) <= 11, hs
assert all(0.9 < v['slope'] < 1.05 for v in A['fits'].values()) and all(1.0 < v['c'] < 2.0 for v in A['rho'].values())
print(json.dumps({"ok": True, "curves": len(cs), "rows": len(R['rows']), "ham_rows": nham, "live_python_solves": live, "formula_mismatches": 0, "h_star_full": {k: v['h_star_full'] for k, v in A['crossover'].items()}, "seconds": round(time.time() - t0, 1)}))
assert time.time() - t0 < 100

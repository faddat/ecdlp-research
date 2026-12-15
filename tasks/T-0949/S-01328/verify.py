import os, sys
try:
    _d = os.path.dirname(os.path.abspath(__file__))
except NameError:
    _d = os.getcwd()
if _d not in sys.path: sys.path.insert(0, _d)
try: os.chdir(_d)
except OSError: pass
import json, math, random, time
import analyze
t0 = time.time()
import zlib, base64
R = json.loads(zlib.decompress(base64.b64decode(open("results.z64").read())))
A = analyze.build(R)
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
cs = R['curves']
for c in cs:
    p, b, r, P, beta, lam, k = c['p'], c['b'], c['r'], tuple(c['P']), c['beta'], c['lam'], c['bits']
    assert p == (1 << k) - c['c'] and c['c'] < 2000 and p % 3 == 1 and isp(p) and isp(r) and r > p // 2 and abs(p + 1 - r) <= 2 * math.isqrt(p) + 1
    assert (P[1] ** 2 - P[0] ** 3 - b) % p == 0 and mul(r, P, p) is None and mul(1, P, p) is not None
    assert (lam * lam + lam + 1) % r == 0 and pow(beta, 3, p) == 1 and beta != 1 and mul(lam, P, p) == (beta * P[0] % p, P[1])
nJ = nR = 0
for res in R['results']:
    for row in res['rows']:
        assert row['rec_eq'] == 1 and row['cens'] == 0
        assert res['mode'] == 'J' or len(row['online']) == 32
        if res['mode'] == 'J':
            M = row['M']; assert row['solved'] == M and row['ver'] == M and row['wrong'] == 0; nJ += M
        else:
            assert row['ver'] == 32; nR += 32
sample = 0
# independent pure-Python single-target class walk (own implementation, no cycle lookahead; restarts on cap)
def solve1(c, seed):
    p, r, P, beta, lam = c['p'], c['r'], tuple(c['P']), c['beta'], c['lam']
    rg = random.Random(seed); n = rg.randrange(1, r); Q = mul(n, P, p); b2 = beta * beta % p; lam2 = lam * lam % r
    S = 64; TB = []
    for _ in range(S): u = rg.randrange(1, r); TB.append((u, mul(u, P, p)))
    def canon(Pt, a, b):
        x, y = Pt; best = None
        for xx, hh in ((x, 1), (x * beta % p, lam), (x * b2 % p, lam2)):
            for yy, h2 in ((y, hh), ((-y) % p, (-hh) % r)):
                key = (xx, yy)
                if best is None or key < best[0]: best = (key, h2)
        return best[0], a * best[1] % r, b * best[1] % r
    dpbits = 5; store = {}; steps = 0
    while steps < 200000:
        src = rg.randrange(2); a = rg.randrange(1, r)
        X = mul(a, P, p); b = 0
        if src: X = add(X, Q, p); b = 1
        X, a, b = canon(X, a, b)
        for _ in range(20 * 2 ** dpbits):
            if (X[0] * 0xD6E8FEB86659FD93 % 2 ** 64) >> (64 - dpbits) == 0:
                if X in store:
                    s2, a2, b2_ = store[X]
                    if s2 != src:
                        (ta, tb), (wa, wb) = ((a, b), (a2, b2_)) if src == 0 else ((a2, b2_), (a, b))
                        if wb % r: return n, (ta - wa) * pow(wb, -1, r) % r, Q, steps
                    break
                store[X] = (src, a, b); break
            u, T = TB[((X[0] * 0x9E3779B97F4A7C15 % 2 ** 64) >> 40) % S]
            Y = add(X, T, p); steps += 1
            if Y is None: break
            X, a, b = canon(Y, (a + u) % r, b)
    return n, None, Q, steps
live = 0
for ci in (0, 1, 2):
    for sd in range(3):
        n, rec, Q, st = solve1(cs[ci], 949000 + 10 * ci + sd)
        if rec is not None:
            assert mul(rec, tuple(cs[ci]['P']), cs[ci]['p']) == Q; live += 1
assert live >= 7
analyze.FAST = True
B = analyze.build(R)
for key in ("J", "R", "fit", "best"):
    for kk, v in B[key].items():
        for f, x in v.items():
            y = A[key][kk][f]
            if x is None or isinstance(x, (list, tuple, dict)): continue
            if isinstance(x, float): assert abs(x - y) <= 1e-9 * max(1, abs(y)), (key, kk, f)
            elif isinstance(x, (int, str)): assert x == y, (key, kk, f)
Jc = [v['n'] for v in B['J'].values()]; Rc = [v['n'] for v in B['R'].values()]
print(json.dumps({"ok": True, "curves": len(cs), "J_cells": len(Jc), "min_campaigns_J": min(Jc), "min_campaigns_R": min(Rc), "J_secrets_verified": nJ, "R_secrets_verified": nR,
                  "live_python_solves": live, "exponent_32": round(B['fit']['32']['exponent'], 3), "ratio_N_32_M32": round(B['J']['32,32']['ratio_N'], 3)}))
assert time.time() - t0 < 55, time.time() - t0

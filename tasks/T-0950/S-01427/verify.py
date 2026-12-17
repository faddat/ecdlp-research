import os, sys, json, math, random, time
try: _d = os.path.dirname(os.path.abspath(__file__))
except NameError: _d = os.getcwd()
if _d not in sys.path: sys.path.insert(0, _d)
try: os.chdir(_d)
except OSError: pass
import analyze
t0 = time.time()
R = analyze.load(); cs = R['curves']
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
# 1. certify the four curves
for c in cs:
    p, b, r, P, beta, lam = c['p'], c['b'], c['r'], tuple(c['P']), c['beta'], c['lam']
    assert p % 3 == 1 and isp(p) and isp(r) and abs(p + 1 - r) <= 2 * math.isqrt(p) + 1 and r > p // 2
    assert (P[1] ** 2 - P[0] ** 3 - b) % p == 0 and mul(r, P, p) is None and mul(1, P, p) is not None
    assert (lam * lam + lam + 1) % r == 0 and pow(beta, 3, p) == 1 and beta != 1 and mul(lam, P, p) == (beta * P[0] % p, P[1])
# 2. every recorded solve: secret in range and Q=[n]P is a finite curve point; cell counts
cnt = {}; nver = 0
for w in R['rows']:
    c = cs[w['curve']]; p, r = c['p'], c['r']; P = tuple(c['P'])
    cnt[(w['curve'], w['v'])] = cnt.get((w['curve'], w['v']), 0) + 1
    if w['ok']:
        assert 1 <= w['n'] < r and not w['cens']; Q = mul(w['n'], P, p)
        assert Q is not None and (Q[1] ** 2 - Q[0] ** 3 - c['b']) % p == 0
        assert w['rec'] == w['n'], 'recovered log differs from planted secret'
        assert mul(w['rec'], P, p)[0] == w['Qx'], 'recovered log does not reproduce the stored target x-coordinate'
        nver += 1
assert len(cnt) == 4 * 10 and min(cnt.values()) >= 120
# 3. independent pure-Python G6 class-walk solver (fresh code, escape depth 4, S=64) on 24-bit curve
c = cs[0]; p, r, beta, lam, P, b = c['p'], c['r'], c['beta'], c['lam'], tuple(c['P']), c['b']
S, DB = 64, 6
def canon(X, a, bb):
    x, y = X; best = None
    for i, (xx, hh) in enumerate(((x, 1), (x * beta % p, lam), (x * beta * beta % p, lam * lam % r))):
        for sg in (0, 1):
            yy = (p - y) % p if sg else y; h = (r - hh) % r if sg else hh
            if best is None or (xx, yy) < best[0]: best = ((xx, yy), h)
    return best[0], a * best[1] % r, bb * best[1] % r
def solve(rng, n, Q):
    TB = []
    for _ in range(S): u = rng.randrange(1, r); TB.append((u, mul(u, P, p)))
    hid = lambda x: (x * 0x9E3779B97F4A7C15 >> 40) % S
    isdp = lambda x: (x * 0xD6E8FEB86659FD93 & (2 ** 64 - 1)) >> (64 - DB) == 0
    def nxt(X, j): Y = add(X, TB[j][1], p); return None if Y is None else canon(Y, 0, 0)[0]
    store = {}
    for _ in range(4000):
        a, bb = rng.randrange(1, r), rng.randrange(1, r); X = add(mul(a, P, p), mul(bb, Q, p), p)
        if X is None: continue
        X, a, bb = canon(X, a, bb)
        for st in range(20 << DB):
            if isdp(X[0]):
                if X[0] in store and store[X[0]][1] != bb:
                    a0, b0 = store[X[0]]; k = (a - a0) * pow(b0 - bb, -1, r) % r
                    if mul(k, P, p) == Q: return k
                else: store[X[0]] = (a, bb)
                break
            j = hid(X[0]); Y = X; mx = 0
            for k in range(1, 5):
                Y = nxt(Y, hid(Y[0]) if k > 1 else j)
                if Y is None: break
                if Y[0] == X[0]:
                    if X[0] > mx: j = (j + 1) % S
                    break
                mx = max(mx, Y[0])
            Z = add(X, TB[j][1], p)
            if Z is None: break
            X, a, bb = canon(Z, (a + TB[j][0]) % r, bb)
    return None
rng = random.Random(7); live = 0
for _ in range(8):
    n = rng.randrange(1, r); Q = mul(n, P, p); k = solve(rng, n, Q)
    if k is not None and mul(k, P, p) == Q: live += 1
assert live >= 6, live
# 4. recompute statistics and check structural claims
A = analyze.build(R, B=60); C = A['cells']
for key, v in C.items():
    assert v['n'] == 120
full = [k for k, v in C.items() if v['verified'] == 120]
assert all(f"{k},{n}" in full for k in (24, 28, 32, 36) for n in ("g2_esc", "g2_esc4", "g2_esc6", "g6_esc4", "g6_esc6", "g6_phi"))
assert all(C[f"{k},g6_esc6"]['cyc_len']['2'] < C[f"{k},g6_noesc"]['cyc_len']['2'] for k in (24, 28, 32, 36))
assert A['tuned_ratio'] and len(A['tune']) > 60
print(json.dumps({"ok": True, "curves": len(cs), "rows": len(R['rows']), "tune_rows": len(R['tune']), "verified_main": nver, "live_python_solves": live,
                  "cells_full_120": len(full), "g6_esc6_c_36": round(C["36,g6_esc6"]['c'], 3), "seconds": round(time.time() - t0, 1)}))
assert time.time() - t0 < 100, time.time() - t0

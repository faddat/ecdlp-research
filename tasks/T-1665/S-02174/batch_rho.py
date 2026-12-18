#!/usr/bin/env python3
"""T-1665: batch DP-rho, one persistent DP table shared by all targets (stdlib only, deterministic, own PRNG).

Setting: prime-order j=0 curve y^2 = x^3 + b over F_p (p = 7 mod 12), base point P of prime order r, targets Q_j = [k_j]P, j < m.
Walk: R = [a]P + [b]Q_t  (t = target of the walk, b fixed for the walk's life, a random). The jump table is TARGET INDEPENDENT
(jumps [s_i]P, index = hash of x), so every walk, whatever its target, follows one functional graph; the invariant R = [a]P + [b]Q_t
is kept by a += s_i. DP = low DB bits of x zero; after every DP the walker restarts at a fresh random (t, a, b).
Table: key = full point (x, y), value = (a, b, t) of the first walk that stored it. Collision of the current DP (a2, b2, t2) with a stored (a1, b1, t1):
  a1 + b1 k_t1 = a2 + b2 k_t2     (both equal the same point, so the same x AND y: no sign ambiguity)
Relations are kept in an affine forest  k_i = al_i * k_parent(i) + be_i  (mod r), roots have al = 1, be = 0.  With find(t1) = (r1, A1, B1),
find(t2) = (r2, A2, B2):  u k_r1 - v k_r2 = w  with u = b1 A1, v = b2 A2, w = a2 - a1 + b2 B2 - b1 B1.
  r1 == r2 : (u - v) k_r = w   -> solves the component if u != v and it is unsolved (productive), else wasted
  r1 != r2 : both solved -> wasted; one solved -> solves the other root (productive); both unsolved -> merge r1 under r2 (productive)
Every productive relation lowers the number of unsolved components by one, so exactly m productive relations are needed.
Every recovered k_j is certified by [k_j]P == Q_j (and compared with the planted k_j) by an independent double-and-add."""
import json, math, sys
M64 = (1 << 64) - 1
class Rng:
    def __init__(s, seed): s.x = seed & M64
    def next(s):
        s.x = (s.x + 0x9E3779B97F4A7C15) & M64; z = s.x
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64; z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
        return z ^ (z >> 31)
    def below(s, n): return s.next() % n
def is_prime(n):
    if n < 2: return False
    sm = (2,3,5,7,11,13,17,19,23,29,31,37)
    for q in sm:
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in sm:
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def add(A, B, p):
    if A is None: return B
    if B is None: return A
    if A[0] == B[0]:
        if (A[1] + B[1]) % p == 0: return None
        l = 3*A[0]*A[0]*pow(2*A[1], -1, p) % p
    else: l = (B[1]-A[1])*pow(B[0]-A[0], -1, p) % p
    x = (l*l - A[0] - B[0]) % p
    return (x, (l*(A[0]-x) - A[1]) % p)
def mul(k, P, p):
    R = None
    while k:
        if k & 1: R = add(R, P, p)
        P = add(P, P, p); k >>= 1
    return R
def sqrt_mod(a, p):                      # p = 3 mod 4
    y = pow(a, (p+1)//4, p); return y if y*y % p == a % p else None
def make_curve(bits, rng):
    while True:
        p = (rng.below((1 << bits) - (1 << (bits-1))) + (1 << (bits-1))) | 1
        if p % 12 != 7 or not is_prime(p): continue
        # p = u^2 + 3 v^2 by brute search over v (small p only)
        sols = []
        v = 1
        while 3*v*v < p:
            u2 = p - 3*v*v; u = math.isqrt(u2)
            if u*u == u2: sols.append((u, v))
            v += 1
        if not sols: continue
        u, v = sols[0]
        for T in {2*u, -2*u, u+3*v, -(u+3*v), u-3*v, -(u-3*v)}:
            N = p + 1 - T
            if N > 3 and is_prime(N) and N != p:
                for _ in range(200):
                    b = rng.below(p-1) + 1; x = rng.below(p); y = sqrt_mod((x**3 + b) % p, p)
                    if y is None or y == 0: continue
                    if mul(N, (x, y), p) is None: return p, b, N, (x, y)
def run(bits, m, seed):
    rng = Rng(seed); p, b, r, P = make_curve(bits, rng)
    ks = [rng.below(r-1) + 1 for _ in range(m)]; Q = [mul(k, P, p) for k in ks]
    J = 64; sj = [rng.below(r-1) + 1 for _ in range(J)]; S = [mul(s, P, p) for s in sj]
    DB = max(2, round(math.log2(math.sqrt(r)/200))); mask = (1 << DB) - 1; cap = 40 << DB
    par = list(range(m)); al = [1]*m; be = [0]*m; val = [0]*m; solved = [False]*m
    def find(i):
        if par[i] == i: return i, 1, 0
        rt, A, B = find(par[i]); nA = al[i]*A % r; nB = (al[i]*B + be[i]) % r
        par[i] = rt; al[i] = nA; be[i] = nB; return rt, nA, nB
    table = {}; unsolved = m; adds = 0; dps = 0
    cnt = dict(within=0, merge=0, cross_solve=0, wasted=0, useless=0)
    W = 8; walkers = []
    def fresh():
        while True:
            t = rng.below(m); a = rng.below(r); bb = rng.below(r-1) + 1
            R = add(mul(a, P, p), mul(bb, Q[t], p), p)
            if R is not None: return [R, a, bb, t, 0]
    walkers = [fresh() for _ in range(W)]
    while unsolved:
        for wi in range(W):
            w = walkers[wi]; R, a, bb, t, st = w
            idx = (R[0] * 0x9E3779B1) % J
            R = add(R, S[idx], p); a = (a + sj[idx]) % r; adds += 1; st += 1
            if R is None: walkers[wi] = fresh(); continue
            w[0], w[1], w[4] = R, a, st
            if R[0] & mask == 0:
                dps += 1
                ent = table.get(R)
                if ent is None: table[R] = (a, bb, t)
                else:
                    a1, b1, t1 = ent
                    if (a1, b1, t1) == (a, bb, t): cnt['useless'] += 1; cnt['wasted'] += 1
                    else:
                        r1, A1, B1 = find(t1); r2, A2, B2 = find(t)
                        u = b1*A1 % r; v = bb*A2 % r; wv = (a - a1 + bb*B2 - b1*B1) % r
                        prod = 0
                        if r1 == r2:
                            c = (u - v) % r
                            if c == 0 or solved[r1]: cnt['wasted'] += 1
                            else: val[r1] = wv*pow(c, -1, r) % r; solved[r1] = True; prod = 1; kind = 'within' if t1 == t else 'cross_solve'
                        elif solved[r1] and solved[r2]: cnt['wasted'] += 1
                        elif solved[r1]: val[r2] = (u*val[r1] - wv)*pow(v, -1, r) % r; solved[r2] = True; prod = 1; kind = 'cross_solve'
                        elif solved[r2]: val[r1] = (wv + v*val[r2])*pow(u, -1, r) % r; solved[r1] = True; prod = 1; kind = 'cross_solve'
                        else:
                            iu = pow(u, -1, r); par[r1] = r2; al[r1] = v*iu % r; be[r1] = wv*iu % r; prod = 1; kind = 'merge'
                        if prod:
                            cnt[kind] += 1; unsolved -= 1
                            if not unsolved: break
                walkers[wi] = fresh()
            elif st > cap: walkers[wi] = fresh()
    rec = []
    for i in range(m):
        rt, A, B = find(i); rec.append((A*val[rt] + B) % r)
    cert = all(rec[i] == ks[i] and mul(rec[i], P, p) == Q[i] for i in range(m))
    return dict(bits=bits, targets=m, p=p, r=r, DB=DB, additions=adds, dps=dps, table_entries=len(table), certified=cert,
                productive=cnt['within']+cnt['merge']+cnt['cross_solve'], **cnt)
if __name__ == '__main__':
    import runpy, io, contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        cres = runpy.run_path('analyze_t1667.py')['out']      # certification of the shipped C-engine data (asserts on any failure)
    cfg = [(24, 8, 1651), (24, 16, 1652), (28, 32, 1653), (32, 64, 1654)]
    out = [run(*c) for c in cfg]
    for o in out: print(json.dumps(o, sort_keys=True))
    print('ECDLP_RESULT_JSON:' + json.dumps(dict(all_certified=all(o['certified'] for o in out), configs=len(out),
          productive_equals_targets=all(o['productive'] == o['targets'] for o in out),
          cross_target_productive=sum(o['merge']+o['cross_solve'] for o in out), c_data_ok=cres['ok'], c_data_runs=cres['runs'], c_data_scalars_equal_planted=cres['recovered_scalars_equal_planted'], within_target_productive=sum(o['within'] for o in out)), sort_keys=True))

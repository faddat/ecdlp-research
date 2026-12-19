#!/usr/bin/env python3
"""R41.3 (T-0104/T-1649) clean experiment.

Measures lag-2 fruitless-cycle rates of four r-adding walk variants on
certified prime-order j=0 curves y^2 = x^3 + b over p = 2^k - c:

  g2  : orbit-canonicalised walk, automorphism group G2 = {+-1}
  g6  : orbit-canonicalised walk, automorphism group G6 = {+-1, +-phi, +-phi^2}
  g2r : random-signed jump walk (eps uniform in {+-1}), no canonicalisation
  g6r : random-unit jump walk (eps uniform in mu_6), no canonicalisation

Every walk carries scalars (a, bb) with R = [a]P + [bb]Q and detects a
fruitless cycle exactly when the (a, bb) pair returns to a value seen in the
last W steps; the lag is recorded. Self-tests included.
"""
import hashlib, json, random, sys
from math import isqrt
sys.path.insert(0, "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b")

def inv(a, p): return pow(a % p, p - 2, p)

def is_prime(n):
    if n < 2: return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % sp == 0: return n == sp
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        ok = False
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: ok = True; break
        if not ok: return False
    return True

def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3: return pow(a, (p + 1) // 4, p)
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, R = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
            if i >= m:
                raise RuntimeError("Tonelli-Shanks failed")
        bb = pow(c, 1 << (m - i - 1), p)
        m, c, t, R = i, bb * bb % p, t * bb % p * bb % p, R * bb % p
    return R

# ---- curve y^2 = x^3 + b ----
def padd(P, Q, p, b):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        m = (3 * x1 * x1) * inv(2 * y1, p) % p
    else:
        m = (y2 - y1) * inv(x2 - x1, p) % p
    x3 = (m * m - x1 - x2) % p
    return (x3, (m * (x1 - x3) - y1) % p)

def pmul(k, P, p, b):
    R = None
    while k:
        if k & 1: R = padd(R, P, p, b)
        P = padd(P, P, p, b)
        k >>= 1
    return R

def on_curve(P, p, b):
    x, y = P
    return (y * y - x * x * x - b) % p == 0

def rand_point(p, b, rng):
    while True:
        x = rng.randrange(2, p)
        y = sqrt_mod((x * x * x + b) % p, p)
        if y is not None: return (x, y)

def order_of(P, p, b):
    m = isqrt(p + 1 + 4 * isqrt(p) + 4) + 1
    tbl = {}
    cur = None
    for j in range(m):
        if cur not in tbl: tbl[cur] = j
        cur = padd(cur, P, p, b)
    gamma = pmul(m, P, p, b)
    if gamma is None: return m
    ng = (gamma[0], (-gamma[1]) % p)
    cur = None
    for i in range(1, m + 3):
        cur = padd(cur, ng, p, b)
        if cur is None: return i * m
        if cur in tbl: return i * m + tbl[cur]
    raise RuntimeError("order not found")

def find_curve(k, rng):
    for c in range(1, 4000, 2):
        p = (1 << k) - c
        if p % 3 != 1 or not is_prime(p): continue
        for b in range(2, 60):
            R = rand_point(p, b, rng)
            n = order_of(R, p, b)
            if n > 4 * isqrt(p) and is_prime(n) and abs(p + 1 - n) <= 2 * isqrt(p) + 2:
                R2 = rand_point(p, b, rng)
                if pmul(n, R2, p, b) is None:
                    return p, b, n
    return None

def setup(p, b, r, rng):
    """Return beta, lam with phi(x,y)=(beta*x,y), [lam]P=phi(P)."""
    e = (p - 1) // 3
    beta = None
    for g0 in range(2, 50):
        cand = pow(g0, e, p)
        if cand != 1 and pow(cand, 3, p) == 1: beta = cand; break
    s3 = sqrt_mod((-3) % r, r)
    c0 = inv(2, r)
    P0 = rand_point(p, b, rng)
    lam = None
    for cand in (((s3 - 1) * c0) % r, ((-s3 - 1) * c0) % r):
        if pmul(cand, P0, p, b) == (beta * P0[0] % p, P0[1]): lam = cand; break
    return beta, lam

def h_index(P, J, salt=0):
    h = hashlib.sha256(("%d,%d,%d" % (P[0], P[1], salt)).encode()).digest()
    return int.from_bytes(h[:8], "big") % J

def walk(kind, p, b, r, lam, beta, J, steps, rng, Pg=None, Qg=None,
         start_alpha=1, start_beta=0, W=64):
    lam_pow = [1, lam, lam * lam % r]
    beta2 = beta * beta % p
    Pg = Pg if Pg is not None else PgGlobals.get('P')
    Qg = Qg if Qg is not None else PgGlobals.get('Q')
    gs = [rng.randrange(1, r) for _ in range(J)]
    jumps = [pmul(g, Pg, p, b) for g in gs]
    R = padd(pmul(start_alpha, Pg, p, b), pmul(start_beta, Qg, p, b), p, b)
    a, bb = start_alpha % r, start_beta % r
    canon = kind in ('g2', 'g6')
    st = {'adds': 0, 'lags': {}, 'escapes': 0, 'units': {}}
    window = []; seen = {}
    salts = {}

    def add_jump(salt):
        nonlocal R, a, bb
        i = h_index(R, J, salt=salt)
        if canon or kind in ('g2h', 'g6h'):
            T = padd(R, jumps[i], p, b)
            if T is None: return True
            if kind in ('g2', 'g2h'):
                if kind == 'g2':
                    u = 1 if T[1] <= (r - 1) // 2 else r - 1
                else:
                    # hashed sign choice: deterministic per point, not by y-half
                    u = 1 if h_index((T[0], T[1]), 2, salt=7777) == 0 else r - 1
                R = T if u == 1 else (T[0], (-T[1]) % p)
                key = u
            else:
                if kind == 'g6':
                    best = None
                    for x, kpow in ((T[0], 0), (beta * T[0] % p, 1), (beta2 * T[0] % p, 2)):
                        for sgn in (1, -1):
                            kk = (x, sgn * T[1] % p)
                            if best is None or kk < best[0]: best = (kk, kpow, sgn)
                else:
                    # hashed orbit representative: min sha256 over the 6 images
                    best = None
                    for x, kpow in ((T[0], 0), (beta * T[0] % p, 1), (beta2 * T[0] % p, 2)):
                        for sgn in (1, -1):
                            cand = (x, sgn * T[1] % p)
                            hsh = hashlib.sha256(('%d,%d' % cand).encode()).digest()
                            if best is None or hsh < best[3]: best = (cand, kpow, sgn, hsh)
                (cx, cy), kpow, sgn = best[0], best[1], best[2]
                u = sgn * lam_pow[kpow] % r
                R = (cx, cy)
                key = (kpow, sgn)
            a = u * (a + gs[i]) % r
            bb = u * bb % r
        else:
            if kind == 'g2r':
                sgn = 1 if rng.randrange(2) == 0 else -1
                eps = sgn
                Jp = jumps[i] if sgn == 1 else (jumps[i][0], (-jumps[i][1]) % p)
                key = sgn
            else:
                kpow = rng.randrange(3)
                sgn = 1 if rng.randrange(2) == 0 else -1
                eps = sgn * lam_pow[kpow] % r
                bm = pow(beta, kpow, p) if kpow else 1
                Jp = (bm * jumps[i][0] % p, sgn * jumps[i][1] % p)
                key = (kpow, sgn)
            T = padd(R, Jp, p, b)
            if T is None: return True
            a = (a + eps * gs[i]) % r
            R = T
        st['units'][key] = st['units'].get(key, 0) + 1
        return False

    while st['adds'] < steps:
        if add_jump(0): return st, (a, bb)
        if R in seen:
            lag = len(window) - seen[R]
            st['lags'][lag] = st['lags'].get(lag, 0) + 1
            st['escapes'] += 1
            window = []; seen = {}
            if add_jump(salts.get((R[0], R[1]), 0) + 1): return st, (a, bb)
            salts[(R[0], R[1])] = salts.get((R[0], R[1]), 0) + 1
            continue
        st['adds'] += 1
        window.append((R, (a, bb)))
        seen[R] = len(window) - 1
        if len(window) > W:
            window.pop(0)
            seen = {pt: i for i, (pt, _) in enumerate(window)}
    return st, (a, bb)

PgGlobals = {}

def self_test():
    rng = random.Random(777)
    p, b, r = find_curve(20, rng)
    assert p % 3 == 1 and is_prime(p) and is_prime(r)
    beta, lam = setup(p, b, r, rng)
    assert (lam * lam + lam + 1) % r == 0
    P = rand_point(p, b, rng)
    assert pmul(lam, P, p, b) == (beta * P[0] % p, P[1])
    n = rng.randrange(1, r)
    Q = pmul(n, P, p, b)
    # consistency of the g6 canonical walk's scalars
    PgGlobals['P'] = P; PgGlobals['Q'] = Q
    import g6_selfcheck
    g6_selfcheck.walk = walk
    g6_selfcheck.pmul = pmul
    g6_selfcheck.padd = padd
    g6_selfcheck.on_curve = on_curve
    g6_selfcheck.main_check.P = P
    g6_selfcheck.main_check.Q = Q
    g6_selfcheck.main_check(p, b, r, lam, beta, J=16, steps=3000, rng=random.Random(1))
    # g6r expected lag-2 rate
    st, _ = walk('g6r', p, b, r, lam, beta, 32, 60000, random.Random(5))
    rate = st['lags'].get(2, 0) / st['adds']
    print("selftest g6r rate", round(rate, 6), "pred", round(1 / (6 * 32), 6))
    return p, b, r, beta, lam, P, n, Q

if __name__ == "__main__":
    self_test()

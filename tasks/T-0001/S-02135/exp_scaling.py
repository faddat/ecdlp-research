#!/usr/bin/env python3
"""Fresh experimental evidence for T-0001 (general ECDLP over prime fields).

Experiment A: confirm Theta(sqrt(r)) scaling of generic algorithms (BSGS and
Pollard rho) on prime-order subgroups of random curves over prime fields.

Experiment B: embedding-degree (MOV transfer applicability) census over many
random curves at moderate bit sizes: how often is the F_{p^k}-reduction
meaningful? Expectation for random curves: k ~ r, i.e. never helpful.

Runs with -I (isolated). Pure gmpy2/stdlib. Prints a JSON line at the end.
"""
import json, math, random, time
import gmpy2
from gmpy2 import mpz

def inv(x, p): return pow(int(x), -1, int(p))

def ec_add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if P != Q: lam = (y2 - y1) * inv((x2 - x1) % p, p) % p
    else: lam = (3 * x1 * x1 + a) * inv(2 * y1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def ec_mul(k, P, a, p):
    k = int(k)
    R, Q = None, P
    while k:
        if k & 1: R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p); k >>= 1
    return R

def count_points(a, b, p):
    sq = {v * v % p: v for v in range(p)}
    cnt = 1
    for x in range(p):
        if (x ** 3 + a * x + b) % p in sq: cnt += 2
    return cnt

def find_prime_order_curve(bits, rng):
    """Random curve with #E(F_p) = r prime (cofactor 1) for small bits."""
    while True:
        p = int(gmpy2.next_prime(rng.getrandbits(bits) | 1))
        a = rng.randrange(1, p)
        b = rng.randrange(1, p)
        if (4 * a ** 3 + 27 * b * b) % p == 0: continue
        n = count_points(a, b, p)
        r = n
        if not gmpy2.is_prime(r): continue
        for x in range(2, p):
            rhs = (x ** 3 + a * x + b) % p
            if rhs != 0 and gmpy2.is_prime(rhs) or True:
                if gmpy2.is_square(rhs):
                    y = int(gmpy2.isqrt(rhs))
                    if y * y == rhs or (p - y) ** 2 == rhs:
                        cand = (x, y if y * y == rhs else p - y)
                        if ec_mul(r, cand, a, p) is None:
                            return p, a, b, cand, r
    # (loop continues on non-generator point)

def embedding_degree(p, r, max_k=10000):
    """ord_r(p); None if > max_k."""
    k, t = 1, p % r
    while t != 1:
        k += 1
        if k > max_k: return None
        t = t * p % r
    return k

def bsgs(Q, P, a, p, r):
    m = gmpy2.isqrt(r - 1) + 1
    tbl = {}
    cur = None
    for j in range(m):
        tbl[cur] = j if cur not in tbl else tbl[cur]
        cur = ec_add(cur, P, a, p)
    factor = ec_mul(p - m, P, a, p) if p != m else (0, 0)
    # factor = [-m]P via scalar reduction: use r-m instead for correctness
    factor = ec_mul((-m) % r, P, a, p)
    gamma = Q
    for i in range(m + 1):
        if gamma is None:
            return (i * m) % r
        if gamma in tbl:
            return (i * m + tbl[gamma]) % r
        gamma = ec_add(gamma, factor, a, p)
    return None

def pollard_rho(Q, P, a, p, r, rng):
    # Floyd-less distinguished points or simple 3-partition Brent cycle:
    # use standard randomized walks with partitions for expected O(sqrt(pi r/4)).
    def H(Pt):
        return Pt[0] % 3
    rng2 = random.Random(12345)
    pts = []
    for _ in range(3):
        c = rng2.randrange(1, r); d = rng2.randrange(1, r)
        pts.append((c, d, ec_add(ec_mul(c, Q, a, p), ec_mul(d, P, a, p), a, p)))
    # deterministic start: x=[a1]Q+[b1]P
    a1 = pts[0][0]; b1 = pts[0][1]
    x = ec_add(ec_mul(a1, Q, a, p), ec_mul(b1, P, a, p), a, p)
    y, a2, b2 = x, a1, b1
    steps = 0
    while steps < 8 * r:
        i = H(x); c, d, _ = pts[i]
        x = ec_add(x, ec_add(ec_mul(c, Q, a, p), ec_mul(d, P, a, p), a, p), a, p)
        a1 = (a1 + c) % r; b1 = (b1 + d) % r
        for _ in range(2):
            i = H(y); c, d, _ = pts[i]
            y = ec_add(y, ec_add(ec_mul(c, Q, a, p), ec_mul(d, P, a, p), a, p), a, p)
            a2 = (a2 + c) % r; b2 = (b2 + d) % r
        steps += 1
        if x == y:
            if a1 == a2: return None, steps
            return (b2 - b1) * inv((a1 - a2) % r, r) % r, steps
    return None, steps

def main():
    rng = random.Random(20261219)
    resA = []
    for bits in (8, 12, 16, 18, 20):
        p, a, b, P0, r = find_prime_order_curve(bits, rng)
        assert gmpy2.is_prime(r)
        k = ec_mul(r, P0, a, p); assert k is None
        x = rng.randrange(1, r); Q = ec_mul(x, P0, a, p)
        t0 = time.time(); xb = bsgs(Q, P0, a, p, r); tb = time.time() - t0
        assert ec_mul(xb, P0, a, p) == Q, "BSGS wrong"
        t0 = time.time(); xr, st = pollard_rho(Q, P0, a, p, r, rng); tr = time.time() - t0
        ok = xr is not None and ec_mul(xr, P0, a, p) == Q
        assert ok, "rho wrong"
        resA.append({"bits_p": bits, "log2_r": round(float(gmpy2.log2(r)), 2),
                     "bsgs_time_s": round(tb, 4), "bsgs_m": int(gmpy2.isqrt(r - 1) + 1),
                     "rho_time_s": round(tr, 4), "rho_steps": st,
                     "sqrt_r": int(gmpy2.isqrt(r))})
    # Experiment B: embedding degree census on random curves at 32 bits
    resB = []
    useful = 0; trials = 30; ks = []
    for _ in range(trials):
        p = int(gmpy2.next_prime(rng.getrandbits(32) | 1))
        a = rng.randrange(1, p); b = rng.randrange(1, p)
        if (4 * a ** 3 + 27 * b * b) % p == 0: continue
        # need a prime-order point: count by enumeration at 20 bits
        p = int(gmpy2.next_prime(rng.getrandbits(20) | 1))
        a = rng.randrange(1, p); b = rng.randrange(1, p)
        if (4 * a ** 3 + 27 * b * b) % p == 0: continue
        n = count_points(a, b, p)
        # take largest prime factor r of n as the subgroup order
        r = largest_prime_factor(n)
        if r < 2 ** 12: continue
        k = embedding_degree(p, r, max_k=10 ** 6)
        ks.append(k)
        if k is not None and float(k) < 0.5 * float(gmpy2.isqrt(r)): useful += 1
    out = {"experiment_A": resA,
           "experiment_B": {"trials": trials, "useful_transfer_frac": useful / max(trials, 1),
                            "max_embedding_degree_seen": max((k for k in ks if k), default=None),
                            "embedding_degree_none_count": sum(1 for k in ks if k is None)}}
    print("RESULT " + json.dumps(out))

_small_primes = [q for q in range(2, 5000) if gmpy2.is_prime(q)]

def small_factor(n):
    fs = []
    for q in _small_primes:
        if q * q > n: break
        while n % q == 0: fs.append(q); n //= q
    return fs, n

def largest_prime_factor(n):
    fs, rest = small_factor(n)
    if rest == 1:
        return max(fs)
    if gmpy2.is_prime(rest): return int(rest)
    # Pollard rho factorization for the cofactor (small enough here)
    m = int(rest)
    while not gmpy2.is_prime(m):
        d = 1
        while d == 1 or d == m:
            c = random.randrange(1, m); x = y = random.randrange(2, m); d = 1
            while d == 1:
                x = (x * x + c) % m; y = (y * y + c) % m; y = (y * y + c) % m
                d = int(gmpy2.gcd(abs(x - y), m))
        m //= d
    return int(m)

if __name__ == "__main__":
    main()

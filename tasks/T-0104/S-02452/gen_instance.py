#!/usr/bin/env python3
"""Fresh instance generator for the j=0 pseudo-Mersenne ECDLP family (T-0104).

Family: E/F_p : y^2 = x^3 + b, a=0, p = 2^k - c prime with p = 1 mod 3,
cofactor h = 1, #E(F_p) = r prime. phi(x,y) = (beta x, y), beta^3=1 mod p, beta!=1.

Point counting: order-of-random-point BSGS + Hasse-window candidate test.
Sextic-twist traces t_j derived from alpha*zeta^j + beta*zeta^(-j); b = g^j for a
generator g (twist classes = F_p^*/(F_p^*)^6 for p = 1 mod 6); every candidate
verified by an independent BSGS count before use.
"""
import cmath, math, random, sys, json
from sympy import isprime, factorint


def add(A, B, a, p):
    if A is None:
        return B
    if B is None:
        return A
    x1, y1 = A; x2, y2 = B
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if A == B:
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def mul(k, A, a, p):
    R = None
    while k:
        if k & 1:
            R = add(R, A, a, p)
        A = add(A, A, a, p)
        k >>= 1
    return R


def random_point(p, b, rng):
    while True:
        x = rng.randrange(2, p)
        rhs = (x ** 3 + b) % p
        if rhs and pow(rhs, (p - 1) // 2, p) == 1:
            return (x, pow(rhs, (p + 1) // 4, p) if p % 4 == 3 else None) if p % 4 == 3 else (x, sqrt_mod(rhs, p))


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if p % 4 == 3:
        r = pow(a, (p + 1) // 4, p)
        return r if (r * r) % p == a else None
    q = p - 1; s = 0
    while q % 2 == 0:
        q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s; cc = pow(z, q, p); t = pow(a, q, p); r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 0; t2 = t
        while t2 != 1:
            t2 = t2 * t2 % p; i += 1
        bb = pow(cc, 1 << (m - i - 1), p)
        m = i; cc = bb * bb % p; t = t * cc % p; r = r * bb % p
    return r if (r * r) % p == a else None


def point_order_bsgs(p, a, b, R):
    """Order of point R on y^2 = x^3 + a x + b via BSGS, Hasse bounded."""
    m = math.isqrt(p) + 2
    tbl = {}
    cur = None
    for i in range(m):
        key = cur if cur is not None else (-1, -1)
        if key not in tbl:
            tbl[key] = i
        cur = add(cur, R, a, p)
    negmR = mul(m, R, a, p)
    negmR = (negmR[0], (p - negmR[1]) % p) if negmR else None
    G = None
    for j in range(m + 1):
        key = G if G is not None else (-1, -1)
        if key in tbl:
            s = j * m + tbl[key]
            if s > 0:
                # reduce to true order via divisors
                order = s
                for f in factorint(s):
                    while order % f == 0 and mul(order // f, R, a, p) is None:
                        order //= f
                return order
        G = add(G, negmR, a, p)
    raise RuntimeError("BSGS order failed")


def count_points(p, a, b, rng):
    lo = p + 1 - math.isqrt(4 * p) - 2
    hi = p + 1 + math.isqrt(4 * p) + 2
    for attempt in range(4):
        R = random_point(p, b, rng)
        s = point_order_bsgs(p, a, b, R)
        cands = []
        base = ((lo + s - 1) // s) * s
        n = base
        while n <= hi:
            cands.append(n)
            n += s
        for N in cands:
            ok = True
            for _ in range(12):
                R2 = random_point(p, b, rng)
                if mul(N, R2, a, p) is not None:
                    ok = False
                    break
            if ok:
                return N
    raise RuntimeError("count failed")


def find_pseudo_mersenne(k, cmax=500, start=1):
    for c in range(start, cmax):
        if c % 2 == 0:
            continue
        p = (1 << k) - c
        if p % 3 == 1 and isprime(p):
            return p, c
    return None, None


def generator_of_fp(p):
    n = p - 1
    fac = set(factorint(n))
    for g in range(2, 500):
        if all(pow(g, (p - 1) // f, p) != 1 for f in fac):
            return g
    raise RuntimeError("no generator")


def gen_instance(k, seed=12345, cmax=20000, max_p_scan=25):
    c = 1
    for scan in range(max_p_scan):
        p, c = find_pseudo_mersenne(k, cmax, start=c + (1 if scan else 0))
        if p is None:
            return None
        inst = try_instance(k, p, c, seed + scan)
        if inst:
            return inst
    return None


def try_instance(k, p, c, seed=12345):
    if p is None:
        return None
    rng = random.Random(seed)
    N1 = count_points(p, 0, 1, rng)
    t = p + 1 - N1
    disc = cmath.sqrt(t * t - 4 * p)
    alpha = (t + disc) / 2.0
    zeta = cmath.exp(2j * cmath.pi / 6)
    traces = []
    for j in range(6):
        tj = alpha * (zeta ** j) + (p / alpha) * (zeta ** (-j))
        tjr = round(tj.real)
        assert abs(tj.real - tjr) < 1e-6 and abs(tj.imag) < 1e-6, (j, tj)
        traces.append((tjr, p + 1 - tjr))
    g = generator_of_fp(p)
    for j in range(6):
        tjr, Nj = traces[j]
        if not isprime(Nj):
            continue
        b = pow(g, j, p)
        Ncheck = count_points(p, 0, b, rng)
        if Ncheck != Nj:
            continue
        beta = pow(g, (p - 1) // 3, p)
        assert beta ** 3 % p == 1 and beta != 1
        while True:
            x = rng.randrange(2, p)
            rhs = (x ** 3 + b) % p
            if rhs and pow(rhs, (p - 1) // 2, p) == 1:
                y = sqrt_mod(rhs, p)
                if y is not None:
                    break
        P = (x, y)
        r = Nj
        s3 = sqrt_mod((-3) % r, r)
        phiP = ((beta * x) % p, y)
        lam = None
        for L in [((-1 + s3) * pow(2, -1, r)) % r, ((-1 - s3) * pow(2, -1, r)) % r]:
            if mul(L, P, 0, p) == phiP:
                lam = L
                break
        if lam is None:
            continue
        return {"k": k, "p": p, "c": c, "b": b, "r": r, "beta": beta, "lam": lam,
                "P": list(P), "t": t, "twist_index": j, "traces": [tr[0] for tr in traces]}
    return None


if __name__ == "__main__":
    for k in [int(a) for a in sys.argv[1:]] or [24, 28, 32, 36]:
        inst = gen_instance(k)
        print(k, json.dumps(inst) if inst else "none", flush=True)

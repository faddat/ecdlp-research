"""T-0876: orbit structure of <-1, phi> on E_b(F_p), y^2 = x^3 + b, p = 1 mod 3, prime group order r.
Census over all p < LIMIT and the six sextic twists of each p."""
import math, random, sys, json
from multiprocessing import Pool
def isprime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    i = 3
    while i * i <= n:
        if n % i == 0: return False
        i += 2
    return True
def sieve(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return s
def prim_root(p, fac):
    g = 2
    while any(pow(g, (p - 1) // q, p) == 1 for q in fac): g += 1
    return g
def factor(n):
    f = []; d = 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0: n //= d
        d += 1
    if n > 1: f.append(n)
    return f
def uv(p):
    v = 0
    while 3 * v * v <= 4 * p:
        u2 = 4 * p - 3 * v * v; u = math.isqrt(u2)
        if u * u == u2: return u, v
        v += 1
def add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)
def mul(k, P, p):
    R = None
    while k:
        if k & 1: R = add(R, P, p)
        P = add(P, P, p); k >>= 1
    return R
def sqrtmod(a, p, z):
    a %= p
    if a == 0: return 0
    if pow(a, (p - 1) // 2, p) != 1: return None
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt * tt % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r
def nonres(p):
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    return z
def one_prime(p):
    """return list of dicts for each prime-order twist of p"""
    rng = random.Random(p)
    u, v = uv(p)
    ts = set()
    for su in (1, -1):
        ts.add(su * u)
        for sv in (1, -1):
            w = su * u + 3 * sv * v
            if w % 2 == 0: ts.add(w // 2)
    orders = sorted(p + 1 - t for t in ts)
    cands = [N for N in orders if isprime(N)]
    out = []
    if not cands: return out
    g = prim_root(p, factor(p - 1)); z = nonres(p)
    beta = pow(g, (p - 1) // 3, p)
    for i in range(6):
        b = pow(g, i, p)
        # find two points != O
        pts = []
        tries = 0
        while len(pts) < 2 and tries < 400:
            tries += 1
            x = rng.randrange(p); y = sqrtmod(x ** 3 + b, p, z)
            if y is not None and y != 0: pts.append((x, y))
        if len(pts) < 2: continue
        for N in cands:
            if 2 * N <= p + 1 + 2 * math.isqrt(p) + 2:
                # N*P = O does not determine the order here: compare with an exact count
                cnt = 1 + sum(1 + (0 if (x ** 3 + b) % p == 0 else (1 if pow((x ** 3 + b) % p, (p - 1) // 2, p) == 1 else -1)) for x in range(p))
                if cnt != N: continue
                ok_order = True
            else:
                ok_order = all(mul(N, P, p) is None for P in pts)
            if ok_order:
                # prime order N: check phi action and six scalars
                P = pts[0]
                phiP = (beta * P[0] % p, P[1])
                lam = None
                for l in range(2, N):  # scan is too slow for big N; use roots of l^2+l+1 mod N instead
                    break
                # roots of l^2 + l + 1 mod N via sqrt(-3)
                zN = nonres(N) if N > 3 else 1
                s = sqrtmod(-3 % N, N, zN) if N > 3 else None
                lams = []
                if N == 3: lams = [1]
                elif s is not None:
                    inv2 = pow(2, -1, N)
                    lams = [(-1 + s) * inv2 % N, (-1 - s) * inv2 % N]
                found = None
                for l in lams:
                    if mul(l, P, p) == phiP: found = l
                if found is None:
                    for bb in (beta * beta % p,):
                        phiP2 = (bb * P[0] % p, P[1])
                        for l in lams:
                            if mul(l, P, p) == phiP2: found = l
                scal = None
                if found is not None:
                    scal = sorted({1, N - 1, found % N, (-found) % N, found * found % N, (-found * found) % N})
                out.append({"p": p, "b_class": i, "r": N, "lam": found, "six_distinct": (scal is not None and len(scal) == 6),
                            "r_mod_6": N % 6, "orbits_formula": (N - 1) // 6 if N % 6 == 1 else None})
    return out
def run(limit, procs=10):
    s = sieve(limit)
    ps = [p for p in range(7, limit, 6) if s[p]]  # p = 1 mod 6
    ps = [p for p in ps if p % 3 == 1]
    with Pool(procs) as pool:
        res = pool.map(one_prime, ps, chunksize=200)
    rows = [r for rr in res for r in rr]
    return ps, rows
if __name__ == "__main__":
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 1 << 20
    ps, rows = run(limit)
    summary = {"limit": limit, "primes_1mod3": len(ps), "prime_order_curves": len(rows),
               "lam_found": sum(1 for r in rows if r["lam"] is not None),
               "six_distinct": sum(1 for r in rows if r["six_distinct"]),
               "r_mod6_eq1": sum(1 for r in rows if r["r_mod_6"] == 1),
               "exceptions": [r for r in rows if not r["six_distinct"] or r["r_mod_6"] != 1]}
    json.dump({"summary": summary, "rows": rows}, open(f"census_{limit}.json", "w"), separators=(",", ":"))
    print(json.dumps(summary)[:1500])

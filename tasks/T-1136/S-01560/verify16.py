import math, random, json, sys, time
def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
class Field:
    """F_{q^n} = F_q[x]/(f), f monic of degree n (list of n+1 coefficients, low to high); elements: tuples of n ints"""
    def __init__(s, q, n, f):
        s.q, s.n, s.f = q, n, list(f); s.Q = q ** n; s.zero = tuple([0]*n); s.one = tuple([1]+[0]*(n-1))
    def add(s, a, b): return tuple((x+y) % s.q for x, y in zip(a, b))
    def sub(s, a, b): return tuple((x-y) % s.q for x, y in zip(a, b))
    def neg(s, a): return tuple((-x) % s.q for x in a)
    def mul(s, a, b):
        q, n, f = s.q, s.n, s.f
        if n == 1: return ((a[0]*b[0]) % q,)
        t = [0]*(2*n-1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b): t[i+j] += x*y
        for d in range(2*n-2, n-1, -1):
            c = t[d] % q
            if c:
                for i in range(n): t[d-n+i] -= c * f[i]
            t[d] = 0
        return tuple(x % q for x in t[:n])
    def pow(s, a, e):
        r = s.one
        while e:
            if e & 1: r = s.mul(r, a)
            a = s.mul(a, a); e >>= 1
        return r
    def inv(s, a): return s.pow(a, s.Q - 2)
    def const(s, c): return tuple([c % s.q] + [0]*(s.n-1))
    def rand(s, rng): return tuple(rng.randrange(s.q) for _ in range(s.n))
    def is_zero(s, a): return all(x == 0 for x in a)
    def sqrt(s, a, rng):
        if s.is_zero(a): return a
        Q = s.Q
        if s.pow(a, (Q-1)//2) != s.one: return None
        # Tonelli-Shanks in F_Q
        m, e = Q - 1, 0
        while m % 2 == 0: m //= 2; e += 1
        while True:
            z = s.rand(rng)
            if not s.is_zero(z) and s.pow(z, (Q-1)//2) != s.one: break
        c = s.pow(z, m); t = s.pow(a, m); r = s.pow(a, (m+1)//2); M = e
        while t != s.one:
            i, t2 = 0, t
            while t2 != s.one: t2 = s.mul(t2, t2); i += 1
            b = c
            for _ in range(M - i - 1): b = s.mul(b, b)
            M = i; c = s.mul(b, b); t = s.mul(t, c); r = s.mul(r, b)
        return r
class Curve:
    def __init__(s, F, a, b): s.F, s.a, s.b = F, a, b
    def on(s, P):
        if P is None: return True
        F = s.F; x, y = P
        return F.mul(y, y) == F.add(F.add(F.mul(F.mul(x, x), x), F.mul(s.a, x)), s.b)
    def neg(s, P): return None if P is None else (P[0], s.F.neg(P[1]))
    def add(s, P, Q):
        F = s.F
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if F.add(y1, y2) == F.zero: return None
            l = F.mul(F.add(F.mul(F.const(3), F.mul(x1, x1)), s.a), F.inv(F.add(y1, y1)))
        else: l = F.mul(F.sub(y2, y1), F.inv(F.sub(x2, x1)))
        x3 = F.sub(F.sub(F.mul(l, l), x1), x2)
        return (x3, F.sub(F.mul(l, F.sub(x1, x3)), y1))
    def mul(s, k, P):
        if k < 0: return s.mul(-k, s.neg(P))
        R = None
        while k:
            if k & 1: R = s.add(R, P)
            P = s.add(P, P); k >>= 1
        return R
    def rand_point(s, rng):
        F = s.F
        while True:
            x = F.rand(rng); rhs = F.add(F.add(F.mul(F.mul(x, x), x), F.mul(s.a, x)), s.b)
            y = F.sqrt(rhs, rng)
            if y is not None: return (x, y)
def poly_mod_mul(a, b, f, q):   # for irreducibility test helpers (coefficient lists low->high)
    t = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): t[i+j] = (t[i+j] + x*y) % q
    n = len(f)-1
    for d in range(len(t)-1, n-1, -1):
        c = t[d]
        if c:
            for i in range(n+1): t[d-n+i] = (t[d-n+i] - c*f[i]) % q
    t = t[:n]
    return t
def polygcd(a, b, q):
    def trim(p):
        while p and p[-1] % q == 0: p = p[:-1]
        return p
    a, b = trim([x % q for x in a]), trim([x % q for x in b])
    while b:
        # a mod b
        inv = pow(b[-1], -1, q)
        while len(a) >= len(b) and a:
            c = a[-1]*inv % q; sh = len(a)-len(b)
            for i in range(len(b)): a[sh+i] = (a[sh+i] - c*b[i]) % q
            a = trim(a)
        a, b = b, a
    return a
def is_irreducible(f, q):
    n = len(f)-1
    if n == 1: return True
    # x^(q^i) mod f for i=1..n//2: gcd(x^(q^i) - x, f) must be 1; and x^(q^n) = x
    xp = [0, 1] + [0]*(n-2)
    def powx(e):
        r = [1] + [0]*(n-1); base = [0, 1] + [0]*(n-2)
        while e:
            if e & 1: r = poly_mod_mul(r, base, f, q)
            base = poly_mod_mul(base, base, f, q); e >>= 1
        return r
    for i in range(1, n//2 + 1):
        h = powx(q**i); h2 = [(h[j] - (1 if j == 1 else 0)) % q for j in range(n)]
        g = polygcd(f, h2, q)
        if len(g) > 1: return False
    return True
def find_irreducible(q, n, rng):
    if n == 1: return [0, 1]
    while True:
        f = [rng.randrange(q) for _ in range(n)] + [1]
        if f[0] != 0 and is_irreducible(f, q): return f

import json as _j
INSTANCES = _j.loads('[{"k": 16, "n": 1, "q": 47189, "f": [0, 1], "Q": 47189, "a": [33037], "b": [2191], "N": 47087, "r": 47087, "h": 1, "P": [[4346], [12964]], "P2": [[15009], [5829]], "rbits": 16, "tries": 4, "secs": 0.0}, {"k": 16, "n": 2, "q": 223, "f": [142, 71, 1], "Q": 49729, "a": [3, 152], "b": [25, 179], "N": 49669, "r": 49669, "h": 1, "P": [[23, 85], [150, 124]], "P2": [[53, 104], [90, 131]], "rbits": 16, "tries": 34, "secs": 0.5}, {"k": 16, "n": 3, "q": 37, "f": [30, 36, 21, 1], "Q": 50653, "a": [15, 28, 16], "b": [27, 31, 24], "N": 50441, "r": 50441, "h": 1, "P": [[11, 18, 27], [14, 35, 36]], "P2": [[28, 17, 4], [14, 10, 4]], "rbits": 16, "tries": 61, "secs": 1.4}, {"k": 16, "n": 4, "q": 17, "f": [15, 10, 3, 3, 1], "Q": 83521, "a": [12, 12, 7, 11], "b": [14, 8, 7, 2], "N": 83401, "r": 83401, "h": 1, "P": [[12, 10, 16, 1], [0, 10, 4, 14]], "P2": [[7, 8, 9, 16], [6, 16, 4, 9]], "rbits": 17, "tries": 39, "secs": 1.3}, {"k": 20, "n": 1, "q": 754973, "f": [0, 1], "Q": 754973, "a": [277031], "b": [407148], "N": 753811, "r": 753811, "h": 1, "P": [[550425], [717971]], "P2": [[509892], [242892]], "rbits": 20, "tries": 50, "secs": 0.2}, {"k": 20, "n": 2, "q": 863, "f": [252, 859, 1], "Q": 744769, "a": [629, 102], "b": [712, 85], "N": 743089, "r": 743089, "h": 1, "P": [[457, 769], [134, 164]], "P2": [[779, 740], [129, 793]], "rbits": 20, "tries": 17, "secs": 0.5}, {"k": 20, "n": 3, "q": 89, "f": [85, 78, 53, 1], "Q": 704969, "a": [82, 81, 4], "b": [53, 64, 82], "N": 704857, "r": 704857, "h": 1, "P": [[4, 52, 48], [45, 59, 22]], "P2": [[33, 85, 0], [10, 48, 8]], "rbits": 20, "tries": 1, "secs": 0.1}, {"k": 20, "n": 4, "q": 29, "f": [4, 4, 17, 2, 1], "Q": 707281, "a": [28, 0, 25, 17], "b": [3, 8, 19, 4], "N": 707029, "r": 707029, "h": 1, "P": [[2, 0, 23, 16], [8, 26, 19, 19]], "P2": [[16, 10, 16, 8], [24, 10, 28, 18]], "rbits": 20, "tries": 25, "secs": 1.5}, {"k": 24, "n": 1, "q": 12079591, "f": [0, 1], "Q": 12079591, "a": [10703500], "b": [9996174], "N": 12082487, "r": 12082487, "h": 1, "P": [[771155], [10915638]], "P2": [[4640194], [7296083]], "rbits": 24, "tries": 1, "secs": 0.0}, {"k": 24, "n": 2, "q": 3469, "f": [1702, 421, 1], "Q": 12033961, "a": [187, 2567], "b": [3060, 151], "N": 12038933, "r": 12038933, "h": 1, "P": [[583, 1046], [243, 2757]], "P2": [[591, 1443], [1839, 2624]], "rbits": 24, "tries": 29, "secs": 2.1}, {"k": 24, "n": 3, "q": 229, "f": [48, 76, 175, 1], "Q": 12008989, "a": [159, 67, 136], "b": [162, 204, 146], "N": 12006679, "r": 12006679, "h": 1, "P": [[3, 127, 105], [23, 201, 47]], "P2": [[135, 183, 199], [4, 108, 138]], "rbits": 24, "tries": 15, "secs": 1.3}, {"k": 24, "n": 4, "q": 59, "f": [26, 55, 8, 35, 1], "Q": 12117361, "a": [53, 8, 58, 24], "b": [27, 26, 8, 1], "N": 12118741, "r": 12118741, "h": 1, "P": [[52, 16, 33, 28], [1, 32, 12, 40]], "P2": [[49, 16, 53, 25], [33, 4, 10, 29]], "rbits": 24, "tries": 44, "secs": 5.9}]')
def tup(x): return tuple(x) if isinstance(x, list) else x
def pt(p): return None if p is None else (tup(p[0]), tup(p[1]))
def verify():
    t0 = time.time(); rows = []; ok = True
    for I in INSTANCES:
        q, n, f, r = I["q"], I["n"], I["f"], I["r"]
        good = isprime(q) and len(f) == n + 1 and f[-1] == 1 and is_irreducible(f, q)
        F = Field(q, n, f); Q = q ** n
        a, b = tup(I["a"]), tup(I["b"])
        disc = F.add(F.mul(F.const(4), F.mul(a, F.mul(a, a))), F.mul(F.const(27), F.mul(b, b)))
        good &= not F.is_zero(disc)
        C = Curve(F, a, b); P = pt(I["P"]); P2 = pt(I["P2"])
        good &= P is not None and C.on(P) and C.mul(r, P) is None            # [r]P = O, P != O
        good &= isprime(r) and I["N"] == r and I["h"] == 1                    # prime order group, cofactor 1
        good &= P2 is not None and C.on(P2) and C.mul(I["N"], P2) is None     # N annihilates a second point; N prime => ord(P2) = N
        # group order: ord(P2) = N prime and N > 4 sqrt(Q) + 1 => N is the only multiple of ord(P2) in the Hasse interval => #E = N
        good &= r > 4 * math.isqrt(Q) + 2 and abs(r - (Q + 1)) <= 2 * math.isqrt(Q) + 2
        sub = all(c == 0 for c in P[0][1:]) if n > 1 else True              # x(P) in the prime subfield?
        good &= (not sub) or n == 1
        good &= F.pow(P[0], Q) == P[0]                                         # field arithmetic sanity: x^Q = x
        rows.append({"k": I["k"], "n": n, "q": q, "Q": Q, "f": f, "r": r, "rbits": r.bit_length(), "ok": bool(good)})
        ok &= bool(good)
    sizes = sorted({I["k"] for I in INSTANCES}); ns = sorted({I["n"] for I in INSTANCES})
    ok &= len(sizes) >= 3 and max(r["rbits"] for r in rows) >= 20 and ns == [1, 2, 3, 4]
    print(json.dumps({"ok": bool(ok), "instances": len(rows), "sizes": sizes, "n_values": ns, "rows": rows, "seconds": round(time.time() - t0, 1)}))
if __name__ == "__main__": verify()

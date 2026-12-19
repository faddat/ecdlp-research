#!/usr/bin/env python3
"""T-1658 (R54) curve certification for j=0 CM curves over pseudo-Mersenne primes.

p = 2^k - c prime, p = 1 mod 3. Candidates for #E(F_p) from Cornacchia:
4p = A^2 + 3B^2 gives six traces t in {+-A, (+-A +- 3B)/2}; for each,
r = p + 1 - t. We certify E_b: y^2 = x^3 + b has order exactly r by checking
[r]X = O for random points X != O on E_b (r prime and Hasse width +-3sqrt(p)
imply r | #E  =>  r = #E  since any proper multiple would exceed the Hasse
interval). Also require r = 1 mod 3, r != p.
"""
import math, random, sys

def is_probable_prime(n):
    if n < 2: return False
    for d in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % d == 0: return n == d
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def tonelli(n, p):
    n %= p
    if n == 0: return 0
    if pow(n, (p-1)//2, p) != 1: return None
    if p % 4 == 3:
        y = pow(n, (p+1)//4, p)
        return y if y*y % p == n else None
    q = p-1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m = s; c = pow(z, q, p); t = pow(n, q, p); y = pow(n, (q+1)//2, p)
    while t != 1:
        i = 0; t2 = t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m = i; c = b*b % p; t = t*c % p; y = y*b % p
    return y

def cornacchia_4p_3s2(p):
    """Solve A^2 + 3B^2 = 4p, p = 1 mod 3, returning A (odd, > sqrt(p))."""
    r0 = tonelli(-3 % p, p)
    # need root r0 of x^2 = -3 mod 4p; lift: choose parity so r0^2 = -3 mod 4p
    for cand in (r0, p - r0):
        for x in (cand, cand + p):
            if (x*x - (-3 % (4*p))) % (4*p) == 0 and x % 2 == 1:
                r0 = x; break
        else:
            continue
        break
    a, b = 2*p, r0
    lim = math.isqrt(4*p)
    while b > lim:
        a, b = b, a % b
    A = b
    rem = 4*p - A*A
    if rem % 3: return None
    B2 = rem // 3
    B = math.isqrt(B2)
    if B*B != B2: return None
    return A, B

def six_traces(A, B):
    ts = [A, -A, (A+3*B)//2, -(A+3*B)//2, (A-3*B)//2, -(A-3*B)//2]
    return ts

def ec_mul(k, P, p):
    R = None; Q = P
    while k:
        if k & 1:
            if R is None: R = Q
            else: R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p); k >>= 1
    return R

def ec_add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1+y2) % p == 0: return None
    if P != Q:
        lam = ((y2-y1) * pow(x2-x1, -1, p)) % p
    else:
        lam = ((3*x1*x1) * pow(2*y1, -1, p)) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)

def primitive_root(p):
    """Primitive root of F_p; factors p-1 with trial division + Pollard rho."""
    n = p - 1
    fs = set()
    d = 2
    while d*d <= n and d < 100000:
        while n % d == 0: fs.add(d); n //= d
        d += 1 if d == 2 else 2
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1: continue
        if is_probable_prime(m): fs.add(m); continue
        # Pollard rho
        while True:
            x = random.randrange(2, m); y = x; c = random.randrange(1, m); g = 1
            while g == 1:
                x = (x*x + c) % m
                y = (y*y + c) % m; y = (y*y + c) % m
                g = math.gcd(abs(x-y), m)
            if g != m:
                stack.append(g); stack.append(m // g); break
    for g in range(2, 1000):
        if all(pow(g, (p-1)//f, p) != 1 for f in fs):
            return g
    raise RuntimeError("no primitive root")

def certify_curve(k, c, rng):
    """Find a certified j=0 curve: returns dict(p, b, Px, Py, r) or None."""
    p = (1 << k) - c
    if not is_probable_prime(p): return None
    if p % 3 != 1: return None
    res = cornacchia_4p_3s2(p)
    if res is None: return None
    A, B = res
    g = primitive_root(p)
    bs = [pow(g, e, p) for e in range(6)]  # six twist classes
    for t in six_traces(A, B):
        r = p + 1 - t
        if r <= 2 or not is_probable_prime(r): continue
        if r % 3 != 1: continue
        if r == p: continue
        for b in bs:
            if b == 0: continue
            # certification: random point X on E_b with [r]X = O, X != O
            for _ in range(30):
                x = rng.randrange(2, p)
                rhs = (x*x*x + b) % p
                y = tonelli(rhs, p)
                if y is None: continue
                X = (x, y)
                if ec_mul(r, X, p) is None:
                    return {"p": p, "b": b, "r": r, "k": k, "c": c}
    return None

if __name__ == "__main__":
    rng = random.Random(1658)
    found = {}
    for k in (40, 44, 48):
        found[k] = []
        tried = 0
        for c in range(1, 200000, 2):
            if len(found[k]) >= 6: break
            p = (1 << k) - c
            if p % 3 != 1: continue
            tried += 1
            if tried % 2 == 0 and tried > 40: continue  # thin the search a bit
            cur = certify_curve(k, c, rng)
            if cur:
                found[k].append(cur)
                print("CERT", k, "c =", c, "r bits", cur["r"].bit_length(), flush=True)
        if len(found[k]) < 2:
            print("FAIL", k, flush=True)
    import json
    print("CURVES:", json.dumps(found))

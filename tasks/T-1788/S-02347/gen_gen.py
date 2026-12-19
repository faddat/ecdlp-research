#!/usr/bin/env python3
"""Certified general short-Weierstrass curves y^2 = x^3 + a*x + b of prime order.
A prime point order n > 4*sqrt(p) inside the Hasse interval forces #E = n, because the
interval has width 4*sqrt(p) and every point order divides #E."""
import json, random, sys

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def isqrt(n): return int(__import__('math').isqrt(n))

def tonelli(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(a, (p+1)//4, p)
    q = p-1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    mm, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q+1)//2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        b = pow(c, 1 << (mm-i-1), p)
        mm, c, t, r = i, b*b % p, t*b%p*b % p, r*b % p
    return r

def ec_add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        lam = (3*x1*x1 + a) % p * pow(2*y1 % p, -1, p) % p
    else:
        lam = (y2-y1) * pow((x2-x1) % p, -1, p) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)

def ec_mul(k, P, p, a):
    if k < 0: 
        P = None if P is None else (P[0], (-P[1]) % p); k = -k
    R = None; Q = P
    while k:
        if k & 1: R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a); k >>= 1
    return R

def point_order_bsgs(P, p, a):
    lim = 2*isqrt(p) + 2
    B = isqrt(2*lim) + 1
    base = ec_mul(p+1, P, p, a)
    table = {}; cur = None
    for j in range(B+1):
        key = (cur[0], cur[1]) if cur is not None else ('O',)
        table.setdefault(key, j)
        cur = ec_add(cur, P, p, a)
    negBP = ec_mul(-B, P, p, a); BP = ec_mul(B, P, p, a)
    imax = lim // B + 2
    T = base
    for i in range(0, imax+1):
        key = (T[0], T[1]) if T is not None else ('O',)
        if key in table:
            t = i*B + table[key]
            if abs(t) <= lim:
                n = p+1-t
                if ec_mul(n, P, p, a) is None: return n
        T = ec_add(T, negBP, p, a)
    T = ec_add(base, BP, p, a)
    for i in range(1, imax+1):
        key = (T[0], T[1]) if T is not None else ('O',)
        if key in table:
            t = -i*B + table[key]
            if abs(t) <= lim:
                n = p+1-t
                if ec_mul(n, P, p, a) is None: return n
        T = ec_add(T, BP, p, a)
    return None

def find(bits, count, seed):
    rng = random.Random(seed); out = []; tried = 0
    while len(out) < count:
        p = rng.randrange(1 << (bits-1), 1 << bits) | 1
        if not is_prime(p): continue
        for _ in range(40):
            tried += 1
            a = rng.randrange(1, p); b = rng.randrange(1, p)
            if (4*a*a%p*a + 27*b*b) % p == 0: continue
            P = None
            for _ in range(60):
                x = rng.randrange(0, p); w = (x*x%p*x + a*x + b) % p
                if pow(w, (p-1)//2, p) != 1: continue
                y = tonelli(w, p)
                if y is None: continue
                P = (x, y); break
            if P is None: continue
            n = point_order_bsgs(P, p, a)
            if n is None or not is_prime(n) or n <= 4*isqrt(p): continue
            assert ec_mul(n, P, p, a) is None
            out.append({'p': p, 'a': a, 'b': b, 'r': n, 'Px': P[0], 'Py': P[1]})
            break
    return out, tried

if __name__ == '__main__':
    bits = int(sys.argv[1]); cnt = int(sys.argv[2]); seed = int(sys.argv[3])
    cs, tried = find(bits, cnt, seed)
    print(json.dumps({'bits': bits, 'tried': tried, 'curves': cs}))

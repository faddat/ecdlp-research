#!/usr/bin/env python3
"""Generate certified prime-order j=0 curves y^2 = x^3 + b over F_p with p = 1 mod 3.
Stdlib only.  Order is found by BSGS over the Hasse interval, so #E is certified by
[#E]P = O with #E prime and #E > 4*sqrt(p) (hence #E = #E(F_p) and the cofactor is 1).
"""
import sys, random, json

_MR_BASES = (2,3,5,7,11,13,17,19,23,29,31,37)
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in _MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n-1: continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else:
            return False
    return True

def ec_add(P, Q, p, b):
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3*x1*x1) % p * pow((2*y1) % p, -1, p) % p
    else:
        lam = (y2-y1) % p * pow((x2-x1) % p, -1, p) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)

def ec_mul(k, P, p, b):
    if k == 0 or P is None: return None
    neg = k < 0
    k = abs(k); R = None; A = P
    while k:
        if k & 1: R = ec_add(R, A, p, b)
        A = ec_add(A, A, p, b); k >>= 1
    if neg and R is not None: R = (R[0], (-R[1]) % p)
    return R

def isqrt(n): 
    x = int(n**0.5)+2
    while x*x > n: x -= 1
    return x

def point_order_bsgs(P, p, b):
    """Return n in the Hasse interval with [n]P = O (n = p+1-t), by BSGS on t."""
    lim = 2*isqrt(p) + 2
    B = isqrt(2*lim) + 1
    base = ec_mul(p+1, P, p, b)                  # need [t]P = [p+1]P
    table = {}
    cur = None
    for j in range(B+1):
        key = (cur[0], cur[1]) if cur is not None else ('O',)
        if key not in table: table[key] = j
        cur = ec_add(cur, P, p, b)
    negBP = ec_mul(-B, P, p, b)
    imax = lim // B + 2
    # i = 0 outward, giant steps built incrementally in both directions
    Tpos = base
    for i in range(0, imax+1):
        key = (Tpos[0], Tpos[1]) if Tpos is not None else ('O',)
        if key in table:
            t = i*B + table[key]
            if abs(t) <= lim:
                n = p+1-t
                if ec_mul(n, P, p, b) is None: return n
        Tpos = ec_add(Tpos, negBP, p, b)
    BP = ec_mul(B, P, p, b)
    Tneg = ec_add(base, BP, p, b)
    for i in range(1, imax+1):
        key = (Tneg[0], Tneg[1]) if Tneg is not None else ('O',)
        if key in table:
            t = -i*B + table[key]
            if abs(t) <= lim:
                n = p+1-t
                if ec_mul(n, P, p, b) is None: return n
        Tneg = ec_add(Tneg, BP, p, b)
    return None

def find_curves(bits, count, seed):
    rng = random.Random(seed)
    out = []
    tried = 0
    while len(out) < count:
        tried += 1
        p = rng.randrange(1 << (bits-1), 1 << bits) | 1
        if p % 3 != 1: continue
        if not is_prime(p): continue
        # beta: primitive cube root of unity mod p
        g = 2
        while pow(g, (p-1)//2, p) == 1 or pow(g, (p-1)//3, p) == 1: g += 1
        beta = pow(g, (p-1)//3, p)
        assert pow(beta,3,p) == 1 and beta != 1
        for _ in range(12):
            b = rng.randrange(1, p)
            # random point on y^2 = x^3 + b
            for _ in range(60):
                x = rng.randrange(0, p)
                w = (x*x % p * x + b) % p
                if pow(w, (p-1)//2, p) != 1: continue
                y = tonelli(w, p)
                if y is None: continue
                P = (x, y); break
            else:
                continue
            n = point_order_bsgs(P, p, b)
            if n is None: continue
            if not is_prime(n): continue
            if n <= 4*isqrt(p): continue
            if n.bit_length() != bits: continue
            out.append({'p': p, 'b': b, 'r': n, 'beta': beta, 'Px': P[0], 'Py': P[1]})
            break
    return out, tried

def tonelli(a, p):
    a %= p
    if a == 0: return 0
    if pow(a,(p-1)//2,p) != 1: return None
    if p % 4 == 3: return pow(a,(p+1)//4,p)
    q = p-1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z,(p-1)//2,p) != p-1: z += 1
    m, c, t, R = s, pow(z,q,p), pow(a,q,p), pow(a,(q+1)//2,p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2*t2 % p; i += 1
        bb = pow(c, 1 << (m-i-1), p)
        m, c, t, R = i, bb*bb % p, t*bb%p*bb%p, R*bb%p
    return R

if __name__ == '__main__':
    bits = int(sys.argv[1]); count = int(sys.argv[2]); seed = int(sys.argv[3])
    cs, tried = find_curves(bits, count, seed)
    print(json.dumps({'bits': bits, 'tried_primes': tried, 'curves': cs}))

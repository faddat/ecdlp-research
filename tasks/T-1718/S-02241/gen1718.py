#!/usr/bin/env python3
"""Certified general prime-order curves y^2 = x^3 + a*x + b over F_p, stdlib only.
Order certified by [n]P = O with n prime and n > 4*sqrt(p), which forces n = #E(F_p).
Each prime p yields two chances: the curve and its quadratic twist (order p+1+t)."""
import sys, json, random

def is_prime(n):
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

def isqrt(n):
    x = int(n ** 0.5) + 2
    while x*x > n: x -= 1
    return x

def mk(p, a, b):
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q
        if x1 == x2:
            if (y1+y2) % p == 0: return None
            lam = (3*x1*x1 + a) % p * pow(2*y1 % p, -1, p) % p
        else:
            lam = (y2-y1) % p * pow((x2-x1) % p, -1, p) % p
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1-x3) - y1) % p)
    def mul(k, P):
        if P is None or k == 0: return None
        neg = k < 0; k = abs(k); R = None; Acc = P
        while k:
            if k & 1: R = add(R, Acc)
            Acc = add(Acc, Acc); k >>= 1
        return (R[0], (-R[1]) % p) if (neg and R) else R
    return add, mul

def tonelli(a, p):
    a %= p
    if a == 0: return 0
    if pow(a,(p-1)//2,p) != 1: return None
    if p % 4 == 3: return pow(a,(p+1)//4,p)
    q, s = p-1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z,(p-1)//2,p) != p-1: z += 1
    m, c, t, R = s, pow(z,q,p), pow(a,q,p), pow(a,(q+1)//2,p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        bb = pow(c, 1 << (m-i-1), p)
        m, c, t, R = i, bb*bb % p, t*bb % p*bb % p, R*bb % p
    return R

def point_on(p, a, b, rng):
    for _ in range(200):
        x = rng.randrange(p)
        w = (x*x % p * x + a*x + b) % p
        if pow(w, (p-1)//2, p) != 1: continue
        y = tonelli(w, p)
        if y: return (x, y)
    return None

def trace(p, a, b, P):
    """t with #E = p+1-t, by BSGS on [p+1]P = [t]P."""
    add, mul = mk(p, a, b)
    lim = 2*isqrt(p) + 2
    B = isqrt(2*lim) + 1
    tbl = {}
    cur = None
    for j in range(B+1):
        key = cur if cur else 'O'
        if key not in tbl: tbl[key] = j
        cur = add(cur, P)
    base = mul(p+1, P)
    step = mul(-B, P)
    T = base
    for i in range(0, lim//B + 3):
        key = T if T else 'O'
        if key in tbl:
            t = i*B + tbl[key]
            if abs(t) <= lim and mul(p+1-t, P) is None: return t
        T = add(T, step)
    step2 = mul(B, P)
    T = add(base, step2)
    for i in range(1, lim//B + 3):
        key = T if T else 'O'
        if key in tbl:
            t = -i*B + tbl[key]
            if abs(t) <= lim and mul(p+1-t, P) is None: return t
        T = add(T, step2)
    return None

def find(bits, count, ntarget, seed):
    rng = random.Random(seed); out = []; tried = 0
    while len(out) < count:
        tried += 1
        p = rng.randrange(1 << (bits-1), 1 << bits) | 1
        if not is_prime(p): continue
        nqr = 2
        while pow(nqr, (p-1)//2, p) != p-1: nqr += 1
        for _ in range(8):
            a = rng.randrange(1, p); b = rng.randrange(1, p)
            if (4*a**3 + 27*b*b) % p == 0: continue
            P0 = point_on(p, a, b, rng)
            if P0 is None: continue
            t = trace(p, a, b, P0)
            if t is None: continue
            for twist in (0, 1):
                if twist:
                    aa = a * pow(nqr,2,p) % p; bb = b * pow(nqr,3,p) % p; n = p+1+t
                else:
                    aa, bb, n = a, b, p+1-t
                if not is_prime(n) or n <= 4*isqrt(p) or n.bit_length() != bits: continue
                add, mul = mk(p, aa, bb)
                Pp = point_on(p, aa, bb, rng)
                if Pp is None or mul(n, Pp) is not None: continue
                tg = []
                for j in range(ntarget):
                    k = rng.randrange(1, n)
                    Q = mul(k, Pp)
                    tg.append({'Qx': Q[0], 'Qy': Q[1], 'n': k})
                out.append({'p': p, 'a': aa, 'b': bb, 'r': n, 'Px': Pp[0], 'Py': Pp[1], 'targets': tg})
                break
            if len(out) == count: break
    return out, tried

if __name__ == '__main__':
    bits, count, ntarget, seed = (int(v) for v in sys.argv[1:5])
    cs, tried = find(bits, count, ntarget, seed)
    insts = []
    for ci, c in enumerate(cs):
        for tg in c['targets']:
            insts.append({'curve': ci, 'p': c['p'], 'a': c['a'], 'b': c['b'], 'r': c['r'],
                          'Px': c['Px'], 'Py': c['Py'], 'Qx': tg['Qx'], 'Qy': tg['Qy'], 'n': tg['n']})
    json.dump({'bits': bits, 'ncurves': len(cs), 'ntargets': ntarget,
               'tried_primes': tried, 'instances': insts}, open(sys.argv[5], 'w'))
    print('curves %d  instances %d  tried_primes %d' % (len(cs), len(insts), tried))

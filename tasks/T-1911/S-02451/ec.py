import random, math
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
class Cnt:
    __slots__=("add","dbl")
    def __init__(s): s.add=0; s.dbl=0
def add(P, Q, p, a, c=None):
    """affine add; None = infinity. counts: add -> 1I 2M 1S ; dbl -> 1I 2M 2S (a-term mult counted in M as 2M total here)"""
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        lam = (3*x1*x1 + a) * pow(2*y1, -1, p) % p
        if c: c.dbl += 1
    else:
        lam = (y2-y1) * pow(x2-x1, -1, p) % p
        if c: c.add += 1
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)
def neg(P, p): return None if P is None else (P[0], (-P[1]) % p)
def mul(k, P, p, a, c=None):
    R = None; B = P
    while k:
        if k & 1: R = add(R, B, p, a, c)
        k >>= 1
        if k: B = add(B, B, p, a, c)
    return R
def sqrt_mod(n, p):
    n %= p
    if n == 0: return 0
    if pow(n, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(n, (p+1)//4, p)
    q = p-1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m = s; cc = pow(z, q, p); t = pow(n, q, p); r = pow(n, (q+1)//2, p)
    while t != 1:
        i = 0; tt = t
        while tt != 1: tt = tt*tt % p; i += 1
        b = pow(cc, 1 << (m-i-1), p); m = i; cc = b*b % p; t = t*cc % p; r = r*b % p
    return r
def rand_point(p, a, b, rng):
    while True:
        x = rng.randrange(p); y = sqrt_mod(x**3 + a*x + b, p)
        if y is not None: return (x, y)
def on_curve(P, p, a, b):
    return P is None or (P[1]*P[1] - P[0]**3 - a*P[0] - b) % p == 0
def order_candidates(P0, p, a):
    lo = p + 1 - 2*math.isqrt(p) - 2; hi = p + 1 + 2*math.isqrt(p) + 2
    W = hi - lo + 1; m = math.isqrt(W) + 1
    baby = {}; B = None
    for j in range(m):
        baby.setdefault(B, []).append(j); B = add(B, P0, p, a)
    mP = B  # m*P0
    R = mul(lo, P0, p, a); negR = neg(R, p)
    out = []; G = negR
    for i in range(m+1):
        for j in baby.get(G, []):
            N = lo + i*m + j
            if lo <= N <= hi: out.append(N)
        G = add(G, neg(mP, p), p, a)
    return out
def factor(n):
    fs = {}; d = 2
    while d < 1 << 20 and d*d <= n:
        while n % d == 0: fs[d] = fs.get(d, 0)+1; n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        if is_prime(n): fs[n] = fs.get(n, 0)+1
        else: return None
    return fs

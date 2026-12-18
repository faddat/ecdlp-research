import random, json, sys, time
from lib import *
def prim_root(p):
    fs = []; n = p-1; q = 2
    while q*q <= n:
        if n % q == 0:
            fs.append(q)
            while n % q == 0: n //= q
        q += 1
    if n > 1: fs.append(n)
    g = 2
    while any(pow(g, (p-1)//q, p) == 1 for q in fs): g += 1
    return g
def count_points(p, a, b):
    sq = set(x*x % p for x in range(1, p))
    s = 1 + p
    for x in range(p):
        v = (x*x*x + a*x + b) % p
        if v == 0: continue
        s += 1 if v in sq else -1
    return s
def base_point(p, b):
    for x in range(1, p):
        v = (x*x*x + b) % p; y = sqrt_mod(v, p)
        if y is not None and y != 0: return (x, y)
def cube_root_unity(p):
    g = 2
    while True:
        z = pow(g, (p-1)//3, p)
        if z != 1: return z
        g += 1
def find_lambda(P, beta, r, p):
    # phi(x,y) = (beta x, y);  lambda in Z_r with [lambda]P = phi(P)
    s = sqrt_mod(-3 % r, r); inv2 = pow(2, -1, r)
    for lam in (((-1 + s) * inv2) % r, ((-1 - s) * inv2) % r):
        if mul(lam, P, 0, p) == ((beta*P[0]) % p, P[1]): return lam
    return None
def horizontal(p, b, P, beta, lam, l_alpha_c=3):
    """kernel of [3]+phi via x([3]Q) = beta x(Q).  Returns (h, KohelMap, u, mu)"""
    f = fpoly(0, b, p); f3 = psub(trim([0, 0, 0, 0, 3]), [], p) if False else trim([0, 0, 0, 0, 3]) 
    # for a=0: psi3 = 3x^4 + 12 b x ; g = x^6 + 20 b x^3 - 8 b^2
    f3 = trim([0, 12*b % p, 0, 0, 3]); g = trim([(-8*b*b) % p, 0, 0, 20*b % p, 0, 0, 1])
    N3 = psub(pmul([0, 1], pmul(f3, f3, p), p), pscal(pmul(f, g, p), 8, p), p)   # x f3^2 - 8 f g
    D3 = pmul(f3, f3, p)
    cond = psub(N3, pscal(pmul([0, 1], D3, p), beta, p), p)
    psi7 = psi_odd(7, 0, b, p)
    h = pgcd(psi7, cond, p)
    return h
if __name__ == "__main__":
    k, c = int(sys.argv[1]), int(sys.argv[2])
    p = 2**k - c; assert is_prime(p) and p % 3 == 1
    g = prim_root(p); beta = cube_root_unity(p)
    print("p", p)
    for i in range(6):
        b = pow(g, i, p); n = count_points(p, 0, b); print(i, b, n, is_prime(n))

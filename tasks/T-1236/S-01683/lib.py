import random, math, sys, json, itertools
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p-1)//2, p) != 1: return None
    q, s = p-1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q+1)//2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m, c, t, r = i, b*b % p, t*b*b % p, r*b % p
    return r
# ---- curve y^2 = x^3 + a x + b, affine points as (x,y) or None
class Ctr:
    M = S = I = 0
def add(P, Q, a, p, ctr=None):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1] + Q[1]) % p == 0: return None
        if ctr: ctr.S += 1; ctr.M += 1 if a == 0 else 2
        lam = (3*P[0]*P[0] + a) * pow(2*P[1], -1, p) % p
        if ctr: ctr.I += 1; ctr.M += 1
    else:
        lam = (Q[1]-P[1]) * pow(Q[0]-P[0], -1, p) % p
        if ctr: ctr.I += 1; ctr.M += 1
    x3 = (lam*lam - P[0] - Q[0]) % p
    if ctr: ctr.S += 1; ctr.M += 1
    y3 = (lam*(P[0]-x3) - P[1]) % p
    return (x3, y3)
def mul(k, P, a, p, ctr=None):
    R = None
    if k < 0: k = -k; P = None if P is None else (P[0], (-P[1]) % p)
    while k:
        if k & 1: R = add(R, P, a, p, ctr)
        k >>= 1
        if k: P = add(P, P, a, p, ctr)
    return R
def on_curve(P, a, b, p): return P is None or (P[1]*P[1] - (P[0]**3 + a*P[0] + b)) % p == 0
# ---- polynomials over F_p (low -> high)
def trim(f):
    while f and f[-1] == 0: f.pop()
    return f
def padd(f, g, p):
    n = max(len(f), len(g)); return trim([((f[i] if i < len(f) else 0) + (g[i] if i < len(g) else 0)) % p for i in range(n)])
def psub(f, g, p):
    n = max(len(f), len(g)); return trim([((f[i] if i < len(f) else 0) - (g[i] if i < len(g) else 0)) % p for i in range(n)])
def pmul(f, g, p):
    if not f or not g: return []
    r = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        if a:
            for j, b in enumerate(g): r[i+j] = (r[i+j] + a*b) % p
    return trim(r)
def pscal(f, c, p): return trim([x*c % p for x in f])
def pdivmod(f, g, p):
    f = f[:]; g = trim(g[:]); dg = len(g)-1; inv = pow(g[-1], -1, p)
    q = [0]*max(0, len(f)-dg)
    while len(f)-1 >= dg and f:
        sh = len(f)-1-dg; c = f[-1]*inv % p; q[sh] = c
        for j in range(len(g)): f[sh+j] = (f[sh+j] - c*g[j]) % p
        trim(f)
    return trim(q), f
def pmod(f, g, p): return pdivmod(f, g, p)[1]
def pmonic(f, p): return pscal(f, pow(f[-1], -1, p), p) if f else f
def pgcd(f, g, p):
    f, g = trim(f[:]), trim(g[:])
    while g: f, g = g, pmod(f, g, p)
    return pmonic(f, p)
def ppowmod(base, e, m, p):
    r = [1]; base = pmod(base, m, p)
    while e:
        if e & 1: r = pmod(pmul(r, base, p), m, p)
        e >>= 1
        if e: base = pmod(pmul(base, base, p), m, p)
    return r
def pderiv(f, p): return trim([f[i]*i % p for i in range(1, len(f))])
def peval(f, x, p):
    r = 0
    for c in reversed(f): r = (r*x + c) % p
    return r
def factor_poly(h, p, rng):
    """monic squarefree h -> list of monic irreducible factors"""
    out = []; X = [0, 1]; f = pmonic(h, p); d = 1; xp = X
    while len(f)-1 >= 2*d:
        xp = ppowmod(xp, p, f, p)
        g = pgcd(psub(xp, X, p), f, p)
        if len(g) > 1:
            out += edf(g, d, p, rng); f, _ = pdivmod(f, g, p); f = pmonic(f, p); xp = pmod(xp, f, p)
        d += 1
    if len(f) > 1: out.append(f)
    return out
def edf(g, d, p, rng):
    n = len(g)-1
    if n == d: return [pmonic(g, p)]
    while True:
        a = trim([rng.randrange(p) for _ in range(n)])
        if len(a) < 2: continue
        t = psub(ppowmod(a, (p**d - 1)//2, g, p), [1], p)
        u = pgcd(t, g, p)
        if 1 < len(u) < len(g):
            q, _ = pdivmod(g, u, p)
            return edf(u, d, p, rng) + edf(pmonic(q, p), d, p, rng)
# ---- division polynomials (short Weierstrass), x-polynomials for odd l
def fpoly(a, b, p): return trim([b % p, a % p, 0, 1])
def psi_odd(l, a, b, p):
    f = fpoly(a, b, p)
    f3 = trim([(-a*a) % p, 12*b % p, 6*a % p, 0, 3 % p])
    g = trim([(-8*b*b - a**3) % p, (-4*a*b) % p, (-5*a*a) % p, 20*b % p, 5*a % p, 0, 1])
    f2 = pmul(f, f, p); f33 = pmul(f3, pmul(f3, f3, p), p)
    if l == 3: return f3
    f5 = psub(pscal(pmul(f2, g, p), 32, p), f33, p)
    if l == 5: return f5
    if l == 7:
        g3 = pmul(g, pmul(g, g, p), p)
        return psub(pmul(f5, f33, p), pscal(pmul(f2, g3, p), 128, p), p)
def power_sums(h, p):
    d = len(h)-1; c = [h[d-i] for i in range(d+1)] + [0]*4   # c[i] = coeff of x^(d-i)
    P1 = (-c[1]) % p
    P2 = (-(c[1]*P1 + 2*c[2])) % p
    P3 = (-(c[1]*P2 + c[2]*P1 + 3*c[3])) % p
    return P1, P2, P3, d
def kohel_codomain(h, a, b, p):
    P1, P2, P3, d = power_sums(h, p)
    t = (6*P2 + 2*d*a) % p; w = (10*P3 + 6*a*P1 + 4*d*b) % p
    return (a - 5*t) % p, (b - 7*w) % p, P1
class KohelMap:
    def __init__(self, h, a, b, p, l):
        self.h, self.a, self.b, self.p, self.l = h, a, b, p, l
        a2, b2, s1 = kohel_codomain(h, a, b, p); self.a2, self.b2, self.s1 = a2, b2, s1
        h1 = pderiv(h, p); h2 = pderiv(h1, p); f = fpoly(a, b, p)
        f1 = trim([a % p, 0, 3])
        hh = pmul(h, h, p)
        # Nx = (l x - 2 s1) h^2 - 2 f1 h' h + 4 f (h'^2 - h h'')
        Nx = pmul([(-2*s1) % p, l % p], hh, p)
        Nx = psub(Nx, pscal(pmul(f1, pmul(h1, h, p), p), 2, p), p)
        Nx = padd(Nx, pscal(pmul(f, psub(pmul(h1, h1, p), pmul(h, h2, p), p), p), 4, p), p)
        self.Nx, self.Nx1, self.hh, self.h1 = Nx, pderiv(Nx, p), hh, h1
    def apply(self, P, ctr=None):
        if P is None: return None
        p = self.p; x, y = P
        hx = peval(self.h, x, p)
        if hx == 0: return "kernel"
        hhx = hx*hx % p; Nx = peval(self.Nx, x, p); Nx1 = peval(self.Nx1, x, p); h1x = peval(self.h1, x, p)
        if ctr:
            d = len(self.h)-1
            ctr.M += d + 1 + 2*(len(self.Nx)-1) + (d-1) + 6; ctr.S += 1; ctr.I += 1
        inv = pow(hx, -1, p); inv2 = inv*inv % p; inv3 = inv2*inv % p
        X = Nx * inv2 % p
        dX = (Nx1*hx - 2*Nx*h1x) % p * inv3 % p
        return (X, y*dX % p)
def iso_scale(P, u, p):  # (X,Y) on y^2=x^3+b'  ->  (u^2 X, u^3 Y) on y^2=x^3+u^6 b'
    return None if P is None else (u*u % p*P[0] % p, pow(u, 3, p)*P[1] % p)

#!/usr/bin/env python3
"""T-1236 verifier (stdlib only). Checks j=0 prime-order curves, degree-7 horizontal endomorphisms pi_7, pi_7bar built by Kohel/Velu,
descending 5- and 7-isogenies to j != 0, order conservation, automorphism collapse, op counts, small-x overlap."""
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
        if ctr: ctr.S += 1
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
            # Horner: h (deg d), Nx, Nx', h'  ->  deg multiplications; then 1 inversion, 1 squaring, 1 mult (inv^3),
            # X = Nx*inv2 (1), dX: Nx'*h, Nx*h', *inv3 (3), Y = y*dX (1)
            ctr.M += (len(self.h)-1) + (len(self.Nx)-1) + (len(self.Nx1)-1) + (len(self.h1)-1) + 1 + 1 + 3 + 1
            ctr.S += 1; ctr.I += 1
        inv = pow(hx, -1, p); inv2 = inv*inv % p; inv3 = inv2*inv % p
        X = Nx * inv2 % p
        dX = (Nx1*hx - 2*Nx*h1x) % p * inv3 % p
        return (X, y*dX % p)
def iso_scale(P, u, p):  # (X,Y) on y^2=x^3+b'  ->  (u^2 X, u^3 Y) on y^2=x^3+u^6 b'
    return None if P is None else (u*u % p*P[0] % p, pow(u, 3, p)*P[1] % p)

# ================= verifier =================
import time, os
H0 = os.path.dirname(os.path.abspath(__file__))
t_start = time.time()
data = json.load(open(os.path.join(H0, "data.json")))
rng = random.Random(2026)
res = dict(curves=0, bits=set(), cert_ok=True, pi7_ok=True, pi7bar_ok=True, comp_ok=True, comm_ok=True, desc5=0, desc7=0,
           desc_ok=True, collapse_ok=True, order_ok=True, overlap_ok=True)
def isqrt(n): return math.isqrt(n)
def hasse_unique(p, r):
    lo, hi = p + 1 - 2*isqrt(p) - 1, p + 1 + 2*isqrt(p) + 1
    return lo <= r <= hi and (hi - lo) < r      # unique multiple of r in the Hasse window
def divides(h, f, p): return pmod(f, h, p) == []
def phi(P, beta, p): return None if P is None else (beta*P[0] % p, P[1])
def check_horizontal(c, key, conj):
    p, b, r, P, beta, lam = c["p"], c["b"], c["r"], tuple(c["P"]), c["beta"], c["lam"]
    d = c[key]; h = d["h"]; u = d["u"]
    be = beta*beta % p if conj else beta
    ok = len(h) == 4 and h[-1] == 1 and divides(h, psi_odd(7, 0, b, p), p)
    f = fpoly(0, b, p); f3 = trim([0, 12*b % p, 0, 0, 3]); g = trim([(-8*b*b) % p, 0, 0, 20*b % p, 0, 0, 1])
    N3 = psub(pmul([0, 1], pmul(f3, f3, p), p), pscal(pmul(f, g, p), 8, p), p); D3 = pmul(f3, f3, p)
    ok &= divides(h, psub(N3, pscal(pmul([0, 1], D3, p), be, p), p), p)       # kernel of [3]+phi (resp. conj)
    km = KohelMap(h, 0, b, p, 7)
    ok &= km.a2 == 0 and pow(u, 6, p)*km.b2 % p == b % p
    mu = (3 + ((-1 - lam) % r)) % r if conj else (3 + lam) % r
    for k in [1] + [rng.randrange(2, r) for _ in range(4)]:
        Q = mul(k, P, 0, p); im = iso_scale(km.apply(Q), u, p)
        ok &= im == mul(mu*k % r, P, 0, p)
    return ok, km, mu
def pi_apply(km, u, Q, p): return iso_scale(km.apply(Q), u, p)
rows = []
overlap_z = []
for c in data:
    p, b, r, P, beta, lam, k = c["p"], c["b"], c["r"], tuple(c["P"]), c["beta"], c["lam"], c["k"]
    res["curves"] += 1; res["bits"].add(p.bit_length())
    ok = (p == 2**k - c["c"] and is_prime(p) and p % 3 == 1 and is_prime(r) and on_curve(P, 0, b, p) and mul(r, P, 0, p) is None
          and mul(1, P, 0, p) is not None and hasse_unique(p, r) and pow(beta, 3, p) == 1 and beta != 1
          and (lam*lam + lam + 1) % r == 0 and mul(lam, P, 0, p) == phi(P, beta, p) and r != p)
    res["cert_ok"] &= ok
    o1, km1, mu1 = check_horizontal(c, "pi7", False); o2, km2, mu2 = check_horizontal(c, "pi7bar", True)
    res["pi7_ok"] &= o1; res["pi7bar_ok"] &= o2
    u1, u2 = c["pi7"]["u"], c["pi7bar"]["u"]
    cm = True; cc = True
    for kk in [1] + [rng.randrange(2, r) for _ in range(3)]:
        Q = mul(kk, P, 0, p)
        cm &= pi_apply(km2, u2, pi_apply(km1, u1, Q, p), p) == mul(7*kk % r, P, 0, p)
        cm &= pi_apply(km1, u1, pi_apply(km2, u2, Q, p), p) == mul(7*kk % r, P, 0, p)
        cc &= pi_apply(km1, u1, phi(Q, beta, p), p) == phi(pi_apply(km1, u1, Q, p), beta, p)
        cc &= pi_apply(km2, u2, phi(Q, beta, p), p) == phi(pi_apply(km2, u2, Q, p), beta, p)
    res["comp_ok"] &= cm; res["comm_ok"] &= cc
    for ls, dd in c["desc"].items():
        l = int(ls); h = dd["h"]; d = (l-1)//2
        okd = len(h) == d+1 and h[-1] == 1 and divides(h, psi_odd(l, 0, b, p), p)
        km = KohelMap(h, 0, b, p, l); a2, b2 = km.a2, km.b2
        disc = (4*pow(a2, 3, p) + 27*b2*b2) % p
        okd &= disc != 0 and a2 != 0           # a' != 0 -> j' != 0
        j = 1728 * 4 * pow(a2, 3, p) % p * pow(disc, -1, p) % p
        okd &= j != 0 and j != 1728 % p
        res["collapse_ok"] &= (j != 0 and j != 1728 % p)          # |Aut| = 2 (p > 3)
        Pp = km.apply(P)
        okd &= Pp != "kernel" and Pp is not None and on_curve(Pp, a2, b2, p)
        okord = Pp is not None and mul(r, Pp, a2, p) is None and hasse_unique(p, r)
        res["order_ok"] &= okord
        for _ in range(4):
            Q1, Q2 = mul(rng.randrange(1, r), P, 0, p), mul(rng.randrange(1, r), P, 0, p)
            S = add(Q1, Q2, 0, p)
            okd &= add(km.apply(Q1), km.apply(Q2), a2, p) == km.apply(S)
        res["desc_ok"] &= okd
        res["desc" + ls] += 1
        # small-x overlap: A = {n in [1,(r-1)/2] : x(nP) < H}, B = same on E' with base P'
        if p.bit_length() <= 18:
            H = int(round(p ** (2/3)))
            M = (r-1)//2; A = set(); B = set(); Qa = P; Qb = Pp
            for n in range(1, M+1):
                if Qa[0] < H: A.add(n)
                if Qb[0] < H: B.add(n)
                Qa = add(Qa, P, 0, p); Qb = add(Qb, Pp, a2, p)
            n1, n2, ip = len(A), len(B), len(A & B)
            mean = n1*n2/M; var = n1*(n2/M)*(1 - n2/M)*(M - n1)/(M - 1)
            overlap_z.append(((ip - mean)/math.sqrt(var)) if var > 0 else 0.0)
    # op counts (one curve is enough but cheap): pi_7 vs [3+lam]Q via double/add + phi + add, plain affine
    if k == 14 and "ops" not in res:
        Q = mul(rng.randrange(2, r), P, 0, p)
        c1 = Ctr(); km1.apply(Q, c1)
        c2 = Ctr(); T2 = add(Q, Q, 0, p, c2); T3 = add(T2, Q, 0, p, c2); T3 = add(T3, phi(Q, beta, p), 0, p, c2); c2.M += 1
        c3 = Ctr(); add(Q, Q, 0, p, c3); c4 = Ctr(); add(Q, T2, 0, p, c4)
        res["ops"] = dict(pi7_kohel=[c1.M + 2, c1.S, c1.I], glv_3_plus_phi=[c2.M, c2.S, c2.I], dbl=[c3.M, c3.S, c3.I], add=[c4.M, c4.S, c4.I])
        # +2 M for the iso scaling (u^2 x, u^3 y)
res["bits"] = sorted(res["bits"])
if overlap_z:
    res["overlap_edges"] = len(overlap_z); res["overlap_max_abs_z"] = round(max(abs(z) for z in overlap_z), 2)
    res["overlap_mean_z"] = round(sum(overlap_z)/len(overlap_z), 3); res["overlap_ok"] = max(abs(z) for z in overlap_z) < 3.5
res["l2_note"] = "no F_p-rational 2-isogeny from a prime-order curve (needs a rational point of order 2, #E odd)"
res["ok"] = bool(res["curves"] >= 16 and res["cert_ok"] and res["pi7_ok"] and res["pi7bar_ok"] and res["comp_ok"] and res["comm_ok"]
                 and res["desc_ok"] and res["collapse_ok"] and res["order_ok"] and res["desc5"] >= 8 and res["desc7"] >= 8 and res["overlap_ok"])
res["seconds"] = round(time.time() - t_start, 1); res["no_sub_sqrt_claim"] = True
print(json.dumps(res, separators=(",", ":")))

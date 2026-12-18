#!/usr/bin/env python3
"""T-1693 verifier (stdlib, deterministic). Reads lab_curves.json (all j=0 lab curves used by the class-walk tasks, 40-52 bits).
Part A (per curve): certifies the premises of the barrier argument: p prime, p = 1 mod 3, r prime, P on y^2 = x^3 + b, [r]P = O,
Hasse and r > 4 sqrt(p) (so #E(F_p) = r, E(F_p) = Z/r), ordinary (t = p+1-r not 0 mod p) with t^2 - 4p = -3 f^2 (CM by an order of Z[omega]),
beta^3 = 1 != beta, lambda^2 + lambda + 1 = 0 != lambda - 1 mod r (ord(lambda) = 3), [lambda]P = (beta x, y), the six maps (beta^k x, +-y) preserve the curve
and send P to six distinct points, and the Frobenius acts as 1 on E(F_p) (pi^2 - t pi + p = 0 reads 1 - t + p = r = 0 mod r).
Part B (per curve): the multiplicative order k of the residue c_psi of small non-unit psi in Z[omega] (psi = 2, 1-omega, 3, 2-omega, 1+2*omega... as a + b*lambda) and the
resulting fold group size 6k; and for orders m = 4..13 dividing r-1 the minimum Eisenstein norm over all lifts of an element of order m, checked against the lemma
N(lift) >= (sqrt(r) - 1)^(2/m)."""
import json, math
def is_prime(n):
    if n < 2: return False
    sm = (2,3,5,7,11,13,17,19,23,29,31,37)
    for q in sm:
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in sm:
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1]+Q[1]) % p == 0: return None
        l = 3*P[0]*P[0]*pow(2*P[1], -1, p) % p
    else: l = (Q[1]-P[1])*pow(Q[0]-P[0], -1, p) % p
    x = (l*l-P[0]-Q[0]) % p; return (x, (l*(P[0]-x)-P[1]) % p)
def mul(k, P, p):
    R = None
    while k:
        if k & 1: R = add(R, P, p)
        P = add(P, P, p); k >>= 1
    return R
def factor(n):
    f = {}
    d = 2
    while d < 1000 and d*d <= n:
        while n % d == 0: f[d] = f.get(d, 0)+1; n //= d
        d += 1
    def rho(n):
        if n % 2 == 0: return 2
        c = 1
        while True:
            x = y = 2; g = 1
            while g == 1:
                x = (x*x+c) % n; y = (y*y+c) % n; y = (y*y+c) % n; g = math.gcd(abs(x-y), n)
            if g != n: return g
            c += 1
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1: continue
        if is_prime(m): f[m] = f.get(m, 0)+1; continue
        g = rho(m); stack += [g, m//g]
    return f
def order(c, r, fr):
    o = r-1
    for q in fr:
        while o % q == 0 and pow(c, o//q, r) == 1: o //= q
    return o
def norm(a, b): return a*a - a*b + b*b
def min_lift_norm(z, lam, r):
    # lattice L = {(a,b): a + b lam = 0 mod r}, basis (r,0), (-lam,1); Lagrange-Gauss reduction under the form a^2 - ab + b^2
    u, v = (r, 0), (-lam % r if False else -lam, 1)
    def ip(x, y): return 2*x[0]*y[0] - x[0]*y[1] - x[1]*y[0] + 2*x[1]*y[1]    # bilinear form of the norm form
    while True:
        if norm(*u) > norm(*v): u, v = v, u
        m = round(ip(u, v) / ip(u, u))
        if m == 0: break
        v = (v[0]-m*u[0], v[1]-m*u[1])
    # nearest point to (z, 0): solve coordinates in basis u,v
    best = None
    # (z,0) = s u + t v  (real s,t); search nearby integers
    det = u[0]*v[1] - u[1]*v[0]
    s = (z*v[1]) / det; t = (-z*u[1]) / det
    for ds in range(-2, 3):
        for dt in range(-2, 3):
            ss, tt = math.floor(s)+ds, math.floor(t)+dt
            a, b = z - ss*u[0] - tt*v[0], 0 - ss*u[1] - tt*v[1]
            n = norm(a, b)
            if best is None or n < best: best = n
    return best
curves = json.load(open('lab_curves.json'))
out = {"ok": True, "curves": len(curves)}
assert len(curves) == 120
sizes = {}
psis = {"2": (2, 0), "1-w": (1, -1), "3": (3, 0), "2-w": (2, -1), "2+w": (2, 1)}
orders = {k: [] for k in psis}; lemma_min = {}; lemma_cnt = {}; nr = {}
fold_min = None
for c in curves:
    p, b, r, P, be, la = c["p"], c["b"], c["r"], tuple(c["P"]), c["beta"], c["lam"]
    assert is_prime(p) and p % 3 == 1 and is_prime(r) and r > 4*math.isqrt(p)+4
    assert (P[1]**2 - P[0]**3 - b) % p == 0 and (4*0 + 27*b*b) % p != 0
    assert mul(r, P, p) is None and abs(p+1-r) <= 2*math.isqrt(p)+2
    t = p+1-r; assert t % p != 0
    D = 4*p - t*t; assert D > 0 and D % 3 == 0 and math.isqrt(D//3)**2 == D//3
    assert be != 1 and pow(be, 3, p) == 1 and (la*la+la+1) % r == 0 and la % r != 1 and pow(la, 3, r) == 1
    assert mul(la, P, p) == (be*P[0] % p, P[1])
    pts = set()
    for k in range(3):
        for s in (1, -1):
            x = pow(be, k, p)*P[0] % p; y = s*P[1] % p
            assert (y*y - x*x % p*x - b) % p == 0; pts.add((x, y))
    assert len(pts) == 6 and (1 - t + p) % r == 0
    sizes[p.bit_length()] = sizes.get(p.bit_length(), 0)+1
    fr = factor(r-1)
    for name, (a_, b_) in psis.items():
        cres = (a_ + b_*la) % r; assert cres not in (0, 1) and cres != r-1
        orders[name].append(order(cres, r, fr) / (r-1))
    for m in (4, 5, 7, 8, 9, 10, 11, 12, 13):        # m = 6 excluded: its elements are the units -omega^k (norm 1)
        if (r-1) % m: continue
        g = 2
        while True:
            z = pow(g, (r-1)//m, r)
            if order(z, r, fr) == m: break
            g += 1
        n = min_lift_norm(z, la, r)
        # lemma: psi^m - 1 in (pi) and psi^m != 1  =>  N(psi^m - 1) >= r  =>  (|psi|^m + 1)^2 >= r  =>  N(psi) >= (sqrt(r) - 1)^(2/m)
        assert n >= (math.sqrt(r) - 1) ** (2.0/m) - 1e-9, (m, n, r)
        nr.setdefault(m, []).append(n / r); lemma_min[m] = min(lemma_min.get(m, 1e300), n / (math.sqrt(r) - 1) ** (2.0/m)); lemma_cnt[m] = lemma_cnt.get(m, 0)+1
out["curves_by_bits"] = {str(k): sizes[k] for k in sorted(sizes)}
out["premises_certified"] = True
out["psi_order_fraction_of_r_minus_1_min"] = {k: round(min(v), 4) for k, v in orders.items()}
out["psi_order_fraction_of_r_minus_1_median"] = {k: round(sorted(v)[len(v)//2], 4) for k, v in orders.items()}
out["lemma_ok"] = True
out["lemma_cases_by_m"] = {str(m): lemma_cnt[m] for m in sorted(lemma_cnt)}
out["lemma_min_ratio_norm_over_bound_by_m"] = {str(m): round(lemma_min[m], 3) for m in sorted(lemma_min)}
out["lift_norm_over_r_min_by_m"] = {str(m): round(min(v), 5) for m, v in sorted(nr.items())}
out["lift_norm_over_r_median_by_m"] = {str(m): round(sorted(v)[len(v)//2], 4) for m, v in sorted(nr.items())}
print(json.dumps(out, sort_keys=True, separators=(',', ':')))

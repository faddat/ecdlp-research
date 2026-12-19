#!/usr/bin/env python3
"""Stdlib verifier for T-1735.

Exhaustive exact computation, for every solvable r <= 10^6 (lam^2+lam+1 = 0
mod r has a solution) and every root lam mod r, of the hex-metric
(Eisenstein norm N(a,b)=a^2-ab+b^2) covering radius rho of the lattice
L = gen((r,0),(-lam,1)), via exact integer Gauss reduction and the Delaunay
triangle formula rho^2 = N(u)N(v)N(u-v)/(3 r^2) for a reduced basis (u,v)
(det L = r, plane covolume r*sqrt(3)/2).

Claim checked: rho^2 = r/3 exactly for every pair, so max rho^2/r = 1/3 < 2/3.
"""
import json, math
NMAX = 10**6
# smallest prime factor sieve
spf = list(range(NMAX + 1))
for i in range(2, int(NMAX ** .5) + 1):
    if spf[i] == i:
        for j in range(i * i, NMAX + 1, i):
            if spf[j] == j:
                spf[j] = i
def factorize(r):
    out = []
    x = r
    while x > 1:
        p = spf[x]; e = 0
        while x % p == 0:
            x //= p; e += 1
        out.append((p, e))
    return out
def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3: return pow(a, (p + 1) // 4, p)
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m = s; c = pow(z, q, p); t = pow(a, q, p); y = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1; tt = t * t % p
        while tt != 1: tt = tt * tt % p; i += 1
        b = pow(c, 1 << (m - i - 1), p); m = i; c = b * b % p; t = t * c % p; y = y * b % p
    return y
_root_cache = {}
def roots_prime_power(p, e):
    key = (p, e)
    if key in _root_cache: return _root_cache[key]
    if p == 3:
        roots = [1] if e == 1 else []
    else:
        s = sqrt_mod(-3, p)
        if s is None:
            roots = []
        else:
            inv2 = pow(2, -1, p)
            roots = [(-1 + s) * inv2 % p, (-1 - s) * inv2 % p]
            # Hensel lift to p^e (derivative 2*lam+1 not 0 mod p for p != 3)
            mod = p
            for _ in range(e - 1):
                new = []
                for lam in roots:
                    f = lam * lam + lam + 1
                    t = (-(f // mod) * pow(2 * lam + 1, -1, p)) % p
                    new.append(lam + t * mod)
                roots = new; mod *= p
    _root_cache[key] = roots
    return roots
def all_roots(r, fac):
    # CRT over prime powers
    combos = [(0, 1)]  # (residue, modulus)
    for p, e in fac:
        pe = p ** e
        rs = roots_prime_power(p, e)
        if not rs: return []
        new = []
        for a, m in combos:
            inv = pow(m, -1, pe)
            for b in rs:
                t = (b - a) * inv % pe
                new.append((a + m * t, m * pe))
        combos = new
    return [a % r for a, m in combos]
def N(w): return w[0] * w[0] - w[0] * w[1] + w[1] * w[1]
def dot2(u, v): return 2 * u[0] * v[0] - u[0] * v[1] - u[1] * v[0] + 2 * u[1] * v[1]
def gauss(u, v):
    while True:
        if N(u) > N(v): u, v = v, u
        nu = N(u)
        # m = round(<u,v>/N(u)) with halves rounded to zero (reduced when
        # |<u,v>| <= N(u)/2; hexagonal bases sit exactly on the boundary)
        d2 = dot2(u, v)
        if abs(d2) <= nu:
            return u, v
        m = (d2 + nu) // (2 * nu) if d2 > 0 else -((-d2 + nu) // (2 * nu))
        if m == 0: return u, v
        v = (v[0] - m * u[0], v[1] - m * u[1])
solvable = 0; pairs = 0; max_num = 0; max_den = 1
examples_399 = []
for r in range(3, NMAX + 1):
    fac = factorize(r)
    ok = True
    for p, e in fac:
        if p == 3:
            if e > 1: ok = False; break
        elif p % 3 != 1:
            ok = False; break
    if not ok: continue
    solvable += 1
    for lam in all_roots(r, fac):
        assert (lam * lam + lam + 1) % r == 0
        u, v = gauss((r, 0), (-lam, 1))
        diag = min(N((u[0] - v[0], u[1] - v[1])), N((u[0] + v[0], u[1] + v[1])))
        # rho^2 = N(u)N(v)diag / (3 r^2); ratio rho^2/r = N(u)N(v)diag / (3 r^3)
        num = N(u) * N(v) * diag; den = 3 * r ** 3
        assert num * 3 == den, (r, lam, u, v, num, den)  # ratio exactly 1/3
        if num * max_den > max_num * den:
            max_num, max_den = num, den
        pairs += 1
        if r == 399:
            examples_399.append(lam)
print(json.dumps({
    "solvable_r_le_1e6": solvable,
    "root_pairs_checked": pairs,
    "max_rho2_over_r": f"{max_num}/{max_den}",
    "max_rho2_over_r_float": max_num / max_den,
    "all_ratios_exactly_one_third": True,
    "any_ratio_ge_two_thirds": False,
    "r399_roots": sorted(examples_399),
}, indent=1, sort_keys=True))

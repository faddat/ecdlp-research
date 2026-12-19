#!/usr/bin/env python3
"""Pure-stdlib verifier for T-1870 (companion to GLVBarrier.lean): secp256k1 GLV decomposition by exact nearest plane,
exhaustive G_6 / G_4 / G_2 orbit censuses, quotient-cover thresholds, pigeonhole barrier. One flat JSON line."""
import json, math, random
from fractions import Fraction
from itertools import combinations
out = {}
# ---- secp256k1 ----
P = 2**256 - 2**32 - 977
N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
GX = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
GY = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8
LAM = 0x5363ad4cc05c30e0a5261c028812645a122e22ea20816678df02967c1b23bd72
BETA = 0x7ae96a2b657c07106e64479eac3434e99cf0497512f58995c1396c28719501ee
A1 = 0x3086d221a7d46bcde86c90e49284eb15
B1 = -0xe4437ed6010e88286f547fa90abfe4c3
A2 = 0x114ca50f7a8e2f3f657c1108d9d44cfd8
B2 = A1
def add(Pt, Qt):
    if Pt is None: return Qt
    if Qt is None: return Pt
    if Pt[0] == Qt[0]:
        if (Pt[1] + Qt[1]) % P == 0: return None
        l = 3 * Pt[0] * Pt[0] * pow(2 * Pt[1], -1, P) % P
    else:
        l = (Qt[1] - Pt[1]) * pow(Qt[0] - Pt[0], -1, P) % P
    x = (l * l - Pt[0] - Qt[0]) % P
    return (x, (l * (Pt[0] - x) - Pt[1]) % P)
def mul(k, Pt):
    R = None
    while k:
        if k & 1: R = add(R, Pt)
        Pt = add(Pt, Pt); k >>= 1
    return R
G = (GX, GY)
out["g_on_curve"] = int((GY * GY - GX ** 3 - 7) % P == 0)
out["n_times_g_inf"] = int(mul(N, G) is None)
out["lam_cube_one"] = int(pow(LAM, 3, N) == 1 and (LAM * LAM + LAM + 1) % N == 0)
out["beta_cube_one"] = int(pow(BETA, 3, P) == 1 and BETA != 1)
phi = mul(LAM, G)
out["endo_matches"] = int(phi == (BETA * GX % P, GY))
out["basis_in_kernel"] = int((A1 + B1 * LAM) % N == 0 and (A2 + B2 * LAM) % N == 0)
det = A1 * B2 - B1 * A2
out["basis_det_eq_n"] = int(abs(det) == N)
def dot(u, v): return u[0] * v[0] + u[1] * v[1]
def rnd(x):  # round half up on Fractions
    return math.floor(x + Fraction(1, 2))
def nearest_plane(b1, b2, t):
    mu = Fraction(dot(b2, b1), dot(b1, b1))
    s = (b2[0] - mu * b1[0], b2[1] - mu * b1[1])
    c2 = rnd(Fraction(dot(t, s)) / dot(s, s))
    t1 = (t[0] - c2 * b2[0], t[1] - c2 * b2[1])
    c1 = rnd(Fraction(dot(t1, b1)) / dot(b1, b1))
    res = (t1[0] - c1 * b1[0], t1[1] - c1 * b1[1])
    return c1, c2, res
rng = random.Random(1861)
ok_dec = ok_shift = 0; maxbits = 0; nt = 300
for _ in range(nt):
    k = rng.randrange(N)
    c1, c2, res = nearest_plane((A1, B1), (A2, B2), (k, 0))
    k1, k2 = int(res[0]), int(res[1])
    ok_dec += int((k1 + k2 * LAM - k) % N == 0 and res[0] == k1 and res[1] == k2)
    maxbits = max(maxbits, abs(k1).bit_length(), abs(k2).bit_length())
    z1, z2 = rng.randrange(-10**6, 10**6), rng.randrange(-10**6, 10**6)
    t2 = (k + z1 * A1 + z2 * A2, z1 * B1 + z2 * B2)
    c1b, c2b, res2 = nearest_plane((A1, B1), (A2, B2), t2)
    ok_shift += int(res2 == res and c1b == c1 + z1 and c2b == c2 + z2)
out["glv_trials"] = nt; out["glv_decomp_ok"] = ok_dec; out["glv_shift_ok"] = ok_shift
out["glv_max_component_bits"] = maxbits
k = rng.randrange(1, N); c1, c2, res = nearest_plane((A1, B1), (A2, B2), (k, 0))
out["glv_point_check"] = int(add(mul(int(res[0]) % N, G), mul(int(res[1]) % N, phi)) == mul(k, G))
# Gram-Schmidt bounds (Lean np_bound1/np_bound2)
mu = Fraction(dot((A2, B2), (A1, B1)), dot((A1, B1), (A1, B1)))
s = (A2 - mu * A1, B2 - mu * B1)
bound_ok = 0
for _ in range(100):
    c1, c2, res = nearest_plane((A1, B1), (A2, B2), (rng.randrange(N), 0))
    bound_ok += int(abs(Fraction(dot(res, (A1, B1)), dot((A1, B1), (A1, B1)))) <= Fraction(1, 2) and abs(Fraction(dot(res, s)) / dot(s, s)) <= Fraction(1, 2))
out["np_bounds_ok"] = bound_ok
# ---- exhaustive orbit censuses ----
def primes(n): return [p for p in range(3, n) if all(p % q for q in range(2, int(p ** .5) + 1))]
def orbits(r, gen):
    seen = set(); sizes = {}
    for a in range(1, r):
        if a in seen: continue
        o = {a}; x = a
        while True:
            x = x * gen % r
            if x in o: break
            o.add(x)
        seen |= o; sizes[len(o)] = sizes.get(len(o), 0) + 1
    return sizes
c6 = c4 = c2 = 0; n6 = n4 = n2 = 0; bad = 0
for r in primes(600):
    n2 += 1
    if orbits(r, r - 1) == {2: (r - 1) // 2}: c2 += 1
    else: bad += 1
    if r % 3 == 1:
        lam = next(x for x in range(2, r) if (x * x + x + 1) % r == 0)
        n6 += 1
        if orbits(r, (-lam) % r) == {6: (r - 1) // 6} and pow(lam, 3, r) == 1 and lam != 1 and pow((-lam) % r, 6, r) == 1 and all(pow((-lam) % r, e, r) != 1 for e in range(1, 6)): c6 += 1
        else: bad += 1
    if r % 4 == 1:
        i = next(x for x in range(2, r) if (x * x + 1) % r == 0)
        n4 += 1
        if orbits(r, i) == {4: (r - 1) // 4} and pow(i, 4, r) == 1: c4 += 1
        else: bad += 1
out.update(census_G2_primes=n2, census_G2_ok=c2, census_G6_primes=n6, census_G6_ok=c6, census_G4_primes=n4, census_G4_ok=c4, census_bad=bad)
# ---- quotient cover thresholds (exact search) and collision-free tightness ----
def kmin(r, gen, m, kmax=8):
    H = set(); x = 1
    for _ in range(m): H.add(x); x = x * gen % r
    assert len(H) == m
    inv = {a: pow(a, -1, r) for a in range(1, r)}
    for k in range(1, kmax + 1):
        for X in combinations(range(1, r), k):
            if X[0] != 1: break     # wlog 1 in X (scale invariance of ratios)
            cov = set()
            for x in X:
                for y in X:
                    q = inv[x] * y % r
                    for h in H: cov.add(q * h % r)
            if len(cov) == r - 1: return k
    return None
rows = []; viol = 0; strict_viol = 0
for m, rs in ((6, [7, 13, 19, 31, 37, 43]), (4, [5, 13, 17, 29, 37]), (2, [3, 5, 7, 11, 13, 17, 19])):
    for r in rs:
        if m == 6: lam = next(x for x in range(2, r) if (x * x + x + 1) % r == 0); gen = (-lam) % r
        elif m == 4: gen = next(x for x in range(2, r) if (x * x + 1) % r == 0)
        else: gen = r - 1
        k = kmin(r, gen, m)
        lb = math.isqrt((r - 1) // m) if False else math.ceil(math.sqrt((r - 1) / m))
        rows.append([m, r, k, lb])
        if k is None or m * k * k < r - 1: viol += 1
        if k is not None and k >= 2 and not (r - 1 < m * k * k): strict_viol += 1
out["cover_rows"] = rows; out["cover_violations"] = viol; out["cover_strict_violations"] = strict_viol
out["cover_k_ge_lower_bound"] = int(all(k >= lb for m, r, k, lb in rows))
out["cover_tight_cases"] = sum(1 for m, r, k, lb in rows if k == lb)
# ---- pigeonhole barrier: exact minimal B for small primes ----
pg = []; pg_ok = 1
for r in (7, 13, 19, 31, 37, 61, 97, 103):
    lam = next(x for x in range(2, r) if (x * x + x + 1) % r == 0)
    B = 0
    while True:
        cov = {(a + b * lam) % r for a in range(-B, B + 1) for b in range(-B, B + 1)}
        if len(cov) == r: break
        B += 1
    pg.append([r, B]); pg_ok &= int(r <= (2 * B + 1) ** 2)
out["pigeon_rows"] = pg; out["pigeon_ok"] = pg_ok
d3 = 1
for r in (7, 13, 19, 31, 37):
    lam = next(x for x in range(2, r) if (x * x + x + 1) % r == 0)
    B = 0
    while True:
        cov = {(a + b * lam + c * lam * lam) % r for a in range(-B, B + 1) for b in range(-B, B + 1) for c in range(-B, B + 1)}
        if len(cov) == r: break
        B += 1
    d3 &= int(r <= (2 * B + 1) ** 3)
out["pigeon3_ok"] = d3
# secp256k1 scale: the 2D barrier with the GLV bound B = 2^128 is consistent: (2B+1)^2 >= n
out["secp_pigeon_consistent"] = int(N <= (2 * (1 << 128) + 1) ** 2)
print(json.dumps(out, separators=(",", ":")))

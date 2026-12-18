#!/usr/bin/env python3
"""
T-1390 (R30.6): Irreducible degree-2 and degree-3 coordinate predicates on certified
24/28/32-bit j=0 elliptic curves (same curves as T-1316 / R30.3).
Pure Python stdlib, deterministic, fast (< 20 s).
"""
import json
import math
import time
from collections import Counter

# Exact certified 24/28/32-bit j=0 curves from T-1316 (y^2 = x^3 + b mod p)
CURVES = [
    {"bits": 24, "p": 16777213,   "b": 1394026,    "r": 16770451,   "P": (15216488, 5912187)},
    {"bits": 28, "p": 268435147,  "b": 109223235,  "r": 268402669,  "P": (41696324, 160333878)},
    {"bits": 32, "p": 4294966981, "b": 1262420551, "r": 4294939651, "P": (3659832132, 1812025548)},
]

# ---------- Deterministic SplitMix64 PRNG ----------
class SplitMix64:
    def __init__(self, seed: int):
        self.state = seed & 0xFFFFFFFFFFFFFFFF

    def next_u64(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return z ^ (z >> 31)

    def randbelow(self, n: int) -> int:
        # Unbiased rejection sampling
        lim = (1 << 64) - ((1 << 64) % n)
        while True:
            v = self.next_u64()
            if v < lim:
                return v % n

# ---------- Number Theory & Curve Certification ----------
def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == q:
            return True
        if n % q == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True

def ec_add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1) * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, P, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p)
        k >>= 1
    return R

def tonelli_shanks(n: int, p: int):
    n %= p
    if n == 0:
        return (0,)
    if pow(n, (p - 1) // 2, p) != 1:
        return ()
    if p % 4 == 3:
        r = pow(n, (p + 1) // 4, p)
        return (r, p - r)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        t2, i = (t * t) % p, 1
        while t2 != 1:
            t2 = (t2 * t2) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return (r, p - r)

def certify_curve(c):
    p, b, r, P = c["p"], c["b"], c["r"], c["P"]
    assert is_prime(p) and is_prime(r)
    assert p % 3 == 1
    assert abs(p + 1 - r) <= int(2 * math.isqrt(p)) + 1
    assert (P[1] * P[1] - (pow(P[0], 3, p) + b)) % p == 0
    assert ec_mul(r, P, p) is None

# ---------- Univariate Polynomial Arithmetic over F_p ----------
def poly_trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a

def poly_add(a, b, p):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(res)

def poly_sub(a, b, p):
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(res)

def poly_mul(a, b, p):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % p
    return poly_trim(res)

def poly_mod(a, b, p):
    a = list(a)
    poly_trim(a)
    b = poly_trim(list(b))
    db = len(b) - 1
    inv_lb = pow(b[-1], -1, p)
    while len(a) - 1 >= db:
        coeff = (a[-1] * inv_lb) % p
        shift = len(a) - 1 - db
        for i in range(db + 1):
            a[shift + i] = (a[shift + i] - coeff * b[i]) % p
        poly_trim(a)
    return a

def poly_gcd(a, b, p):
    a = poly_trim(list(a))
    b = poly_trim(list(b))
    while b:
        a, b = b, poly_mod(a, b, p)
    if a:
        inv = pow(a[-1], -1, p)
        a = [(c * inv) % p for c in a]
    return a

def poly_powmod(base, exp, mod, p):
    res = [1]
    cur = poly_mod(base, mod, p)
    while exp > 0:
        if exp & 1:
            res = poly_mod(poly_mul(res, cur, p), mod, p)
        cur = poly_mod(poly_mul(cur, cur, p), mod, p)
        exp >>= 1
    return res

def poly_roots_fp(f, p, rng):
    """Find all distinct roots in F_p of univariate polynomial f(x) via Cantor-Zassenhaus."""
    f = poly_trim([c % p for c in f])
    if len(f) <= 1:
        return []
    roots = []
    if f[0] == 0:
        roots.append(0)
        while f and f[0] == 0:
            f = f[1:]
    if len(f) <= 1:
        return sorted(set(roots))
    # g = gcd(f(x), x^p - x) has exact distinct F_p-roots of f
    xp = poly_powmod([0, 1], p, f, p)
    g = poly_gcd(f, poly_sub(xp, [0, 1], p), p)
    stack = [g] if len(g) > 1 else []
    half = (p - 1) // 2
    while stack:
        h = stack.pop()
        deg = len(h) - 1
        if deg == 0:
            continue
        if deg == 1:
            roots.append((-h[0] * pow(h[1], -1, p)) % p)
            continue
        # Split h using (x + a)^((p-1)/2) - 1
        while True:
            a = rng.randbelow(p)
            t = poly_powmod([a, 1], half, h, p)
            d = poly_gcd(h, poly_sub(t, [1], p), p)
            if 0 < len(d) - 1 < deg:
                # Divide h by d
                q = []
                rem = list(h)
                dd = len(d) - 1
                inv_ld = pow(d[-1], -1, p)
                while len(rem) - 1 >= dd:
                    c = (rem[-1] * inv_ld) % p
                    sh = len(rem) - 1 - dd
                    if not q:
                        q = [0] * (sh + 1)
                    q[sh] = c
                    for i in range(dd + 1):
                        rem[sh + i] = (rem[sh + i] - c * d[i]) % p
                    poly_trim(rem)
                stack.append(d)
                stack.append(poly_trim(q))
                break
    return sorted(set(roots))

def poly_eval(f, x, p):
    acc = 0
    for c in reversed(f):
        acc = (acc * x + c) % p
    return acc

# ---------- Matrix / Determinant over F_p & F_p[x] for Smoothness Certificates ----------
def det_fp(M, p):
    n = len(M)
    A = [[v % p for v in row] for row in M]
    det = 1
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv == -1:
            return 0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = (-det) % p
        pv = A[col][col]
        det = (det * pv) % p
        inv = pow(pv, -1, p)
        for r in range(col + 1, n):
            if A[r][col]:
                fac = (A[r][col] * inv) % p
                for c in range(col, n):
                    A[r][c] = (A[r][c] - fac * A[col][c]) % p
    return det

def solve_nullspace_fp(rows, ncols, p):
    """Return one nonzero vector in right nullspace of rows (m x ncols) over F_p, or None."""
    m = len(rows)
    A = [[v % p for v in row] for row in rows]
    piv_cols = []
    r = 0
    for c in range(ncols):
        if r >= m:
            break
        piv = -1
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [(v * inv) % p for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                A[i] = [(A[i][j] - fac * A[r][j]) % p for j in range(ncols)]
        piv_cols.append(c)
        r += 1
    free_cols = [c for c in range(ncols) if c not in piv_cols]
    if not free_cols:
        return None
    basis = []
    for fc in free_cols:
        vec = [0] * ncols
        vec[fc] = 1
        for row_idx, pc in enumerate(piv_cols):
            vec[pc] = (-A[row_idx][fc]) % p
        basis.append(vec)
    return basis

def sylvester_res_y_deg2(u, v, p):
    """
    Exact Sylvester resultant Res_y(u(x,y), v(x,y)) in F_p[x] where
    u = u2(x)*y^2 + u1(x)*y + u0(x), v = v2(x)*y^2 + v1(x)*y + v0(x).
    Each entry is a univariate polynomial list in F_p[x].
    """
    u2, u1, u0 = u
    v2, v1, v0 = v
    # 4x4 Sylvester matrix [[u2,u1,u0,0],[0,u2,u1,u0],[v2,v1,v0,0],[0,v2,v1,v0]]
    # Exact closed-form 4x4 determinant of 2x2-quadratic Sylvester matrix:
    # Let p0 = u2*v0 - u0*v2, p1 = u2*v1 - u1*v2, p2 = u1*v0 - u0*v1
    # Res = p0^2 - p1*p2
    p0 = poly_sub(poly_mul(u2, v0, p), poly_mul(u0, v2, p), p)
    p1 = poly_sub(poly_mul(u2, v1, p), poly_mul(u1, v2, p), p)
    p2 = poly_sub(poly_mul(u1, v0, p), poly_mul(u0, v1, p), p)
    return poly_sub(poly_mul(p0, p0, p), poly_mul(p1, p2, p), p)

# ---------- Degree-2 and Degree-3 Polynomial Representation & Smoothness ----------
# Degree 2: [c20, c11, c02, c10, c01, c00]
# Degree 3: [c30, c21, c12, c03, c20, c11, c02, c10, c01, c00]

def is_smooth_conic(c, p):
    c20, c11, c02, c10, c01, c00 = c
    if (c11 == 0 and c02 == 0) or (c20 == 0 and c11 == 0 and c02 == 0):
        return False  # require genuinely y-dependent degree-2 conic
    M = [
        [2 * c20, c11, c10],
        [c11, 2 * c02, c01],
        [c10, c01, 2 * c00],
    ]
    return det_fp(M, p) != 0

def is_smooth_cubic(c, p):
    """
    Certify projective cubic F(X,Y,Z)=0 is smooth in P^2(F_p-bar),
    which implies F is 100% absolutely irreducible over F_p-bar (non-product).
    """
    c30, c21, c12, c03, c20, c11, c02, c10, c01, c00 = c
    if c03 == 0:
        return False  # require full degree-3 in y (so deg R = 9 and not multiple of y^2-x^3-b)
    # 1. Check line at infinity Z=0: F_X(X,Y,0), F_Y(X,Y,0), F_Z(X,Y,0)
    # Since c03 != 0, X=0,Y=1 gives F_Y(0,1,0)=3*c03 != 0 (p>3). So check X=1, Y=y:
    fx_inf = [3 * c30 % p, 2 * c21 % p, c12 % p]
    fy_inf = [c21 % p, 2 * c12 % p, 3 * c03 % p]
    fz_inf = [c20 % p, c11 % p, c02 % p]
    g_inf = poly_gcd(poly_gcd(fx_inf, fy_inf, p), fz_inf, p)
    if len(g_inf) > 1:
        return False
    # 2. Check affine chart Z=1: F_x, F_y, F_z as degree-2 in y over F_p[x]
    # F_x = c12*y^2 + (2*c21*x + c11)*y + (3*c30*x^2 + 2*c20*x + c10)
    # F_y = 3*c03*y^2 + (2*c12*x + 2*c02)*y + (c21*x^2 + c11*x + c01)
    # F_z = c02*y^2 + (c11*x + 2*c01)*y + (c20*x^2 + 2*c10*x + 3*c00)
    # Note leading y-coeff of F_y is constant 3*c03 != 0, so no root escapes to y=inf!
    u_fx = ([c12 % p], [c11 % p, 2 * c21 % p], [c10 % p, 2 * c20 % p, 3 * c30 % p])
    u_fy = ([3 * c03 % p], [2 * c02 % p, 2 * c12 % p], [c01 % p, c11 % p, c21 % p])
    u_fz = ([c02 % p], [2 * c01 % p, c11 % p], [3 * c00 % p, 2 * c10 % p, c20 % p])
    # Trim inner polynomials
    u_fx = tuple(poly_trim(list(q)) for q in u_fx)
    u_fy = tuple(poly_trim(list(q)) for q in u_fy)
    u_fz = tuple(poly_trim(list(q)) for q in u_fz)
    res1 = sylvester_res_y_deg2(u_fy, u_fx, p)
    res2 = sylvester_res_y_deg2(u_fy, u_fz, p)
    if not res1 or not res2:
        return False
    g = poly_gcd(res1, res2, p)
    return len(g) == 1  # gcd == 1 => no common (x,y) in F_p-bar^2!

def eval_poly2(c, x, y, p):
    c20, c11, c02, c10, c01, c00 = c
    return (c20 * x * x + c11 * x * y + c02 * y * y + c10 * x + c01 * y + c00) % p

def eval_poly3(c, x, y, p):
    c30, c21, c12, c03, c20, c11, c02, c10, c01, c00 = c
    x2 = (x * x) % p
    y2 = (y * y) % p
    return (c30 * x2 * x + c21 * x2 * y + c12 * x * y2 + c03 * y2 * y
            + c20 * x2 + c11 * x * y + c02 * y2 + c10 * x + c01 * y + c00) % p

def exact_zeros_on_curve(deg, c, p, b, rng):
    """
    Compute exact set of affine zeros of f(x,y)=0 on E: y^2 = x^3 + b (mod p)
    via exact algebraic reduction f(x,y) = A(x) + y*B(x) and R(x) = A(x)^2 - (x^3+b)*B(x)^2.
    """
    if deg == 2:
        c20, c11, c02, c10, c01, c00 = c
        A = poly_trim([(c00 + c02 * b) % p, c10 % p, c20 % p, c02 % p])
        B = poly_trim([c01 % p, c11 % p])
        ev = eval_poly2
    else:
        c30, c21, c12, c03, c20, c11, c02, c10, c01, c00 = c
        A = poly_trim([(c00 + c02 * b) % p, (c10 + c12 * b) % p, c20 % p, (c30 + c02) % p, c12 % p])
        B = poly_trim([(c01 + c03 * b) % p, c11 % p, c21 % p, c03 % p])
        ev = eval_poly3

    rhs = [b % p, 0, 0, 1]  # x^3 + b
    R = poly_sub(poly_mul(A, A, p), poly_mul(rhs, poly_mul(B, B, p), p), p)
    deg_R = len(R) - 1
    assert 0 <= deg_R <= 3 * deg, f"Unexpected deg(R)={deg_R} > {3*deg}"
    x_roots = poly_roots_fp(R, p, rng)
    zeros = []
    for x in x_roots:
        rhs_val = (pow(x, 3, p) + b) % p
        ys = tonelli_shanks(rhs_val, p)
        for y in ys:
            if ev(c, x, y, p) == 0:
                # Independent curve & polynomial verification
                assert (y * y - rhs_val) % p == 0
                zeros.append((x, y))
    zeros = sorted(set(zeros))
    assert len(zeros) <= 3 * deg
    return zeros, deg_R

def build_saturating_conic(curve, rng):
    """Interpolate a smooth conic through 5 rational points on E -> 6th point rational by sum(P_i)=O."""
    p, b, r, P = curve["p"], curve["b"], curve["r"], curve["P"]
    while True:
        ks = set()
        while len(ks) < 5:
            ks.add(1 + rng.randbelow(r - 1))
        pts = [ec_mul(k, P, p) for k in sorted(ks)]
        # Also require sum of 5 points not equal to any -P_i (so 6th point is distinct!)
        s_sum = sum(ks) % r
        k6 = (-s_sum) % r
        if k6 == 0 or k6 in ks:
            continue
        rows = [[(x * x) % p, (x * y) % p, (y * y) % p, x % p, y % p, 1] for x, y in pts]
        basis = solve_nullspace_fp(rows, 6, p)
        if not basis or len(basis) != 1:
            continue
        c = basis[0]
        if is_smooth_conic(c, p):
            zeros, deg_R = exact_zeros_on_curve(2, c, p, b, rng)
            if len(zeros) == 6:
                return c, zeros, deg_R

def build_saturating_cubic(curve, rng):
    """Interpolate a smooth cubic through 8 rational points on E -> 9th point rational by sum(P_i)=O."""
    p, b, r, P = curve["p"], curve["b"], curve["r"], curve["P"]
    while True:
        ks = set()
        while len(ks) < 8:
            ks.add(1 + rng.randbelow(r - 1))
        s_sum = sum(ks) % r
        k9 = (-s_sum) % r
        if k9 == 0 or k9 in ks:
            continue
        pts = [ec_mul(k, P, p) for k in sorted(ks)]
        rows = []
        for x, y in pts:
            x2 = (x * x) % p
            y2 = (y * y) % p
            rows.append([(x2 * x) % p, (x2 * y) % p, (x * y2) % p, (y2 * y) % p,
                         x2, (x * y) % p, y2, x, y, 1])
        basis = solve_nullspace_fp(rows, 10, p)
        if not basis or len(basis) != 2:
            continue
        # Nullspace is 2-dimensional: spanned by E (y^2 - x^3 - b) and an independent cubic!
        # Take a random linear combination with c03 != 0
        a1 = 1 + rng.randbelow(p - 1)
        a2 = 1 + rng.randbelow(p - 1)
        c = [(a1 * basis[0][j] + a2 * basis[1][j]) % p for j in range(10)]
        if is_smooth_cubic(c, p):
            zeros, deg_R = exact_zeros_on_curve(3, c, p, b, rng)
            if len(zeros) == 9:
                return c, zeros, deg_R

def precompute_byte_tables(P, p):
    """4-limb 8-bit precomputed table for fast exact [s]P on 32-bit curves."""
    tables = []
    base = P
    for _ in range(4):
        tbl = [None] * 256
        cur = None
        for i in range(1, 256):
            cur = ec_add(cur, base, p)
            tbl[i] = cur
        tables.append(tbl)
        base = ec_add(cur, base, p)  # 256 * old_base
    return tables

def ec_mul_fast(s, tables, p):
    acc = None
    for k in range(4):
        byte = (s >> (8 * k)) & 0xFF
        if byte:
            acc = ec_add(acc, tables[k][byte], p)
    return acc

def clopper_pearson_upper(k, n, alpha=0.025):  # two-sided 95% CP upper (1 - 0.025^(1/n)), matching T-1316
    """Exact upper bound for k=0 (1 - alpha^(1/n)); normal/Wilson fallback if k>0."""
    if k == 0:
        return 1.0 - (alpha ** (1.0 / n))
    # Exact Wilson upper bound for small k > 0 (95% two-sided z=1.959964)
    z = 1.959963984540054
    ph = k / n
    denom = 1.0 + z * z / n
    center = ph + z * z / (2 * n)
    rad = z * math.sqrt((ph * (1 - ph) + z * z / (4 * n)) / n)
    return (center + rad) / denom

def main():
    t0 = time.time()
    N_RAND = 250       # 100 random smooth irreducible conics + 100 cubics per curve
    N_SAT = 6          # 6 constructed saturating smooth conics + 6 cubics per curve
    N_SAMPLES = 20000  # 20,000 independent scalar samples per curve (matches T-1316)

    per_curve = {}
    total_polys = 0
    total_zeros_verified = 0
    all_within_3D = True
    no_simple_3D_minus_1 = True
    saturating_deg2_ok = True
    saturating_deg3_ok = True
    total_sample_hits = 0

    for c in CURVES:
        certify_curve(c)
        bits, p, b, r, P = c["bits"], c["p"], c["b"], c["r"], c["P"]
        rng = SplitMix64(0x139000 + bits)

        # 1. Generate 100 random smooth irreducible degree-2 conics
        rand2 = []
        while len(rand2) < N_RAND:
            coeffs = [rng.randbelow(p) for _ in range(6)]
            if not is_smooth_conic(coeffs, p):
                continue
            zeros, deg_R = exact_zeros_on_curve(2, coeffs, p, b, rng)
            rand2.append((coeffs, zeros, deg_R))

        # 2. Generate 100 random smooth irreducible degree-3 cubics
        rand3 = []
        while len(rand3) < N_RAND:
            coeffs = [rng.randbelow(p) for _ in range(10)]
            if not is_smooth_cubic(coeffs, p):
                continue
            zeros, deg_R = exact_zeros_on_curve(3, coeffs, p, b, rng)
            rand3.append((coeffs, zeros, deg_R))

        # 3. Generate 6 saturating smooth irreducible degree-2 & 6 degree-3
        sat2 = [build_saturating_conic(c, rng) for _ in range(N_SAT)]
        sat3 = [build_saturating_cubic(c, rng) for _ in range(N_SAT)]

        # Audit bounds and sum(P_i)=O (no simple z=3D-1)
        hist2 = Counter(len(z) for _, z, _ in rand2)
        hist3 = Counter(len(z) for _, z, _ in rand3)
        for _, z, deg_R in rand2:
            total_polys += 1
            total_zeros_verified += len(z)
            if len(z) > 6:
                all_within_3D = False
            if len(z) == 5 and deg_R == 6:
                # Could only happen via tangency (double root); check if square-free!
                no_simple_3D_minus_1 = False
        for _, z, deg_R in rand3:
            total_polys += 1
            total_zeros_verified += len(z)
            if len(z) > 9:
                all_within_3D = False
            if len(z) == 8 and deg_R == 9:
                no_simple_3D_minus_1 = False
        abel_sum_checks = 0
        for _, z, _ in rand2 + sat2:
            if len(z) == 6:
                acc = None
                for pt in z:
                    acc = ec_add(acc, pt, p)
                assert acc is None, "Abel sum != O on 6-zero conic"
                abel_sum_checks += 1
        for _, z, _ in rand3 + sat3:
            if len(z) == 9:
                acc = None
                for pt in z:
                    acc = ec_add(acc, pt, p)
                assert acc is None, "Abel sum != O on 9-zero cubic"
                abel_sum_checks += 1
        for _, z, _ in sat2:
            total_polys += 1
            total_zeros_verified += len(z)
            if len(z) != 6:
                saturating_deg2_ok = False
        for _, z, _ in sat3:
            total_polys += 1
            total_zeros_verified += len(z)
            if len(z) != 9:
                saturating_deg3_ok = False

        # 4. Independent blind scalar sampling (20,000 samples) on 24 documented predicates:
        #    8 rand_deg2, 8 rand_deg3, 4 sat_deg2, 4 sat_deg3
        tables = precompute_byte_tables(P, p)
        srng = SplitMix64(0x1390A0 + bits)
        eval_d2 = [rand2[i][0] for i in range(8)] + [sat2[i][0] for i in range(4)]
        eval_d3 = [rand3[i][0] for i in range(8)] + [sat3[i][0] for i in range(4)]
        eval_d2_z = [len(rand2[i][1]) for i in range(8)] + [len(sat2[i][1]) for i in range(4)]
        eval_d3_z = [len(rand3[i][1]) for i in range(8)] + [len(sat3[i][1]) for i in range(4)]
        hits_d2 = [0] * len(eval_d2)
        hits_d3 = [0] * len(eval_d3)

        for _ in range(N_SAMPLES):
            s = 1 + srng.randbelow(r - 1)
            x, y = ec_mul_fast(s, tables, p)
            x2 = (x * x) % p
            xy = (x * y) % p
            y2 = (y * y) % p
            x3 = (x2 * x) % p
            x2y = (x2 * y) % p
            xy2 = (x * y2) % p
            y3 = (y2 * y) % p
            for idx, co in enumerate(eval_d2):
                if (co[0] * x2 + co[1] * xy + co[2] * y2 + co[3] * x + co[4] * y + co[5]) % p == 0:
                    hits_d2[idx] += 1
            for idx, co in enumerate(eval_d3):
                if (co[0] * x3 + co[1] * x2y + co[2] * xy2 + co[3] * y3
                        + co[4] * x2 + co[5] * xy + co[6] * y2 + co[7] * x + co[8] * y + co[9]) % p == 0:
                    hits_d3[idx] += 1

        sum_hits = sum(hits_d2) + sum(hits_d3)
        total_sample_hits += sum_hits

        # Summary stats for rand2 and rand3
        z2_vals = [len(z) for _, z, _ in rand2]
        z3_vals = [len(z) for _, z, _ in rand3]
        m2 = sum(z2_vals) / len(z2_vals)
        m3 = sum(z3_vals) / len(z3_vals)
        se2 = math.sqrt(sum((v - m2) ** 2 for v in z2_vals) / (len(z2_vals) * (len(z2_vals) - 1)))
        se3 = math.sqrt(sum((v - m3) ** 2 for v in z3_vals) / (len(z3_vals) * (len(z3_vals) - 1)))

        max_pair_coll = (9 * 8) / (r * (r - 1))
        per_curve[f"b{bits}"] = {
            "p": p,
            "b": b,
            "r": r,
            "rand_deg2": {
                "n": N_RAND,
                "mean_z": round(m2, 4),
                "ci95_half": round(1.9695 * se2, 4),
                "max_z": max(z2_vals),
                "hist": {str(k): hist2[k] for k in sorted(hist2)},
                "exact_mean_prob": round(m2 / r, 10),
            },
            "rand_deg3": {
                "n": N_RAND,
                "mean_z": round(m3, 4),
                "ci95_half": round(1.9695 * se3, 4),
                "max_z": max(z3_vals),
                "hist": {str(k): hist3[k] for k in sorted(hist3)},
                "exact_mean_prob": round(m3 / r, 10),
            },
            "sat_deg2": {
                "n": N_SAT,
                "all_exact_6": all(len(z) == 6 for _, z, _ in sat2),
                "sample_coeffs_0": sat2[0][0],
                "sample_zeros_0_count": len(sat2[0][1]),
            },
            "abel_sum_zero_verified": abel_sum_checks,
            "sat_deg3": {
                "n": N_SAT,
                "all_exact_9": all(len(z) == 9 for _, z, _ in sat3),
                "sample_coeffs_0": sat3[0][0],
                "sample_zeros_0_count": len(sat3[0][1]),
            },
            "sampling_20k": {
                "n_samples": N_SAMPLES,
                "predicates_tested": len(eval_d2) + len(eval_d3),
                "hits_deg2_rand8": hits_d2[:8],
                "hits_deg2_sat4": hits_d2[8:],
                "hits_deg3_rand8": hits_d3[:8],
                "hits_deg3_sat4": hits_d3[8:],
                "total_hits": sum_hits,
                "exact_expected_total_hits": round(N_SAMPLES * (sum(eval_d2_z) + sum(eval_d3_z)) / r, 6),
                "cp95_upper_per_zero_cell": round(clopper_pearson_upper(0, N_SAMPLES), 7),
                "cp95_upper_pooled_480k": round(clopper_pearson_upper(sum_hits, N_SAMPLES * 24), 8),
                "max_analytic_prob_9_over_r": round(9.0 / r, 10),
                "max_pair_collision_prob": float(f"{max_pair_coll:.4e}"),
            },
        }

    elapsed = round(time.time() - t0, 3)
    out = {
        "ok": bool(all_within_3D and saturating_deg2_ok and saturating_deg3_ok),
        "task": "T-1390",
        "elapsed_s": elapsed,
        "curves_certified": 3,
        "total_smooth_irreducible_polys": total_polys,
        "total_zeros_verified_on_E": total_zeros_verified,
        "all_counts_le_3D": all_within_3D,
        "no_z_eq_3D_minus_1_observed": no_simple_3D_minus_1,
        "r30_1_tight_for_irreducible_deg2": saturating_deg2_ok,
        "r30_1_tight_for_irreducible_deg3": saturating_deg3_ok,
        "total_sample_hits_across_1440k_evals": total_sample_hits,
        "no_asymptotic_claim": True,
        "curves": per_curve,
    }
    print(json.dumps(out, separators=(",", ":")))

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Task T-0001: Unconditional Algebraic-Interpolation, Implicit Bivariate-Relation,
and Rational Scalar-Inversion Degree Barriers for General Prime-Field ECDLP.

Pure Python (stdlib only), deterministic seed, exhaustive exact F_p linear algebra
verification of Theorems 1-4 across 14 curves spanning all prime-field regimes
(r < p, r > p, anomalous r = p, cofactor h > 1, MOV k = 1, CM j = 0 and j = 1728),
plus calibrated classical BSGS and negation-map Pollard rho baselines (16..24 bits).
"""

import json
import math
import random
import sys
import time


# ============================================================================
# 1. Exact F_p Arithmetic & Elliptic Curve Operations
# ============================================================================

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23):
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


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def tonelli_shanks(n: int, p: int):
    n %= p
    if n == 0:
        return 0
    if legendre(n, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
    return r


def ec_add(P, Q, a: int, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_neg(P, p: int):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def ec_mul(k: int, P, a: int, p: int):
    if k == 0 or P is None:
        return None
    if k < 0:
        P = ec_neg(P, p)
        k = -k
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def curve_points(a: int, b: int, p: int):
    pts = [None]
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            pts.append((x, 0))
        elif legendre(rhs, p) == 1:
            y = tonelli_shanks(rhs, p)
            pts.append((x, y))
            pts.append((x, (p - y) % p))
    return pts


def factor_int(n: int):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def find_generator_of_order(a: int, b: int, p: int, r: int):
    pts = curve_points(a, b, p)
    N = len(pts)
    assert N % r == 0
    h = N // r
    for P in pts:
        if P is None:
            continue
        G = ec_mul(h, P, a, p)
        if G is not None and ec_mul(r, G, a, p) is None:
            return G, N, h
    raise RuntimeError(f"No point of order {r} on ({p},{a},{b})")


def embedding_degree(p: int, r: int) -> int:
    if p % r == 0:
        return 0  # anomalous
    k = 1
    cur = p % r
    while cur != 1:
        cur = (cur * p) % r
        k += 1
        if k > r:
            return -1
    return k


# ============================================================================
# 2. Exact F_p Polynomials, GCD, Nullspace & Riemann-Roch Engine
# ============================================================================

def poly_trim(f, p: int):
    f = [c % p for c in f]
    while f and f[-1] == 0:
        f.pop()
    return f


def poly_add(f, g, p: int):
    n = max(len(f), len(g))
    res = [((f[i] if i < len(f) else 0) + (g[i] if i < len(g) else 0)) % p for i in range(n)]
    return poly_trim(res, p)


def poly_sub(f, g, p: int):
    n = max(len(f), len(g))
    res = [((f[i] if i < len(f) else 0) - (g[i] if i < len(g) else 0)) % p for i in range(n)]
    return poly_trim(res, p)


def poly_mul(f, g, p: int):
    if not f or not g:
        return []
    res = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if a == 0:
            continue
        for j, b in enumerate(g):
            res[i + j] = (res[i + j] + a * b) % p
    return poly_trim(res, p)


def poly_mod(f, g, p: int):
    f = poly_trim(f, p)
    g = poly_trim(g, p)
    if not g:
        raise ZeroDivisionError
    inv_lc = pow(g[-1], -1, p)
    dg = len(g) - 1
    while len(f) - 1 >= dg and f:
        coef = (f[-1] * inv_lc) % p
        shift = len(f) - 1 - dg
        for i in range(dg + 1):
            f[shift + i] = (f[shift + i] - coef * g[i]) % p
        f = poly_trim(f, p)
    return f


def poly_gcd(f, g, p: int):
    f = poly_trim(f, p)
    g = poly_trim(g, p)
    while g:
        f, g = g, poly_mod(f, g, p)
    if f:
        inv_lc = pow(f[-1], -1, p)
        f = [(c * inv_lc) % p for c in f]
    return f


def nullspace_fp(rows, ncols: int, p: int):
    """Exact right nullspace basis of an m x ncols matrix over F_p."""
    mat = [[x % p for x in row] for row in rows]
    m = len(mat)
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if mat[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv = pow(mat[r][c], -1, p)
        row_r = mat[r]
        for j in range(c, ncols):
            row_r[j] = (row_r[j] * inv) % p
        for i in range(m):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                row_i = mat[i]
                for j in range(c, ncols):
                    row_i[j] = (row_i[j] - fac * row_r[j]) % p
        pivots.append(c)
        r += 1
    piv_set = set(pivots)
    basis = []
    for free in range(ncols):
        if free in piv_set:
            continue
        vec = [0] * ncols
        vec[free] = 1
        for row_idx, pc in enumerate(pivots):
            vec[pc] = (-mat[row_idx][free]) % p
        basis.append(vec)
    return basis


def rr_basis_specs(D: int):
    """Basis monomials of L(D*O): (x_deg, y_deg) with 2*x_deg + 3*y_deg <= D."""
    specs = []
    for i in range(D // 2 + 1):
        specs.append((i, 0))
    if D >= 3:
        for i in range((D - 3) // 2 + 1):
            specs.append((i, 1))
    return specs


def eval_rr_basis(pt, specs, p: int):
    x, y = pt
    out = []
    xpow = [1]
    max_i = max((i for i, _ in specs), default=0)
    for _ in range(max_i):
        xpow.append((xpow[-1] * x) % p)
    for i, j in specs:
        out.append((xpow[i] * (y if j == 1 else 1)) % p)
    return out


def rr_coeffs_to_uv(coeffs, specs, p: int):
    max_u = max((i for i, j in specs if j == 0), default=-1)
    max_v = max((i for i, j in specs if j == 1), default=-1)
    u = [0] * (max_u + 1) if max_u >= 0 else []
    v = [0] * (max_v + 1) if max_v >= 0 else []
    for c, (i, j) in zip(coeffs, specs):
        if j == 0:
            u[i] = c % p
        else:
            v[i] = c % p
    return poly_trim(u, p), poly_trim(v, p)


def rr_function_degree(u, v, p: int) -> int:
    du = 2 * (len(u) - 1) if u else -1
    dv = 2 * (len(v) - 1) + 3 if v else -1
    return max(du, dv, 0)


def exact_rational_degree_on_E(uA, vA, uB, vB, a: int, b: int, p: int) -> int:
    """
    Compute exact function-field degree deg_E(A/B) where A = uA(x) + y*vA(x),
    B = uB(x) + y*vB(x) in L(D*O), accounting for any common affine zeros on E(F_pbar).
    """
    dA = rr_function_degree(uA, vA, p)
    dB = rr_function_degree(uB, vB, p)
    fE = [b % p, a % p, 0, 1]  # x^3 + a*x + b
    # Norms N(A) = uA^2 - fE*vA^2, N(B) = uB^2 - fE*vB^2
    nA = poly_sub(poly_mul(uA, uA, p), poly_mul(fE, poly_mul(vA, vA, p), p), p)
    nB = poly_sub(poly_mul(uB, uB, p), poly_mul(fE, poly_mul(vB, vB, p), p), p)
    # Cross-term A * conj(B) = (uA*uB - fE*vA*vB) + y*(vA*uB - uA*vB)
    # A point (x0, y0) is a common zero of A and B iff x0 is a root of gcd(nA, nB)
    # and (uA*vB - vA*uB)(x0) = 0 (for y0 != 0) or uA(x0) = uB(x0) = 0 (for y0 = 0).
    # More simply: common x-only factor g_both = gcd(uA, vA, uB, vB) contributes 2*deg(g_both)
    # common zeros. After dividing out g_both, any remaining common zero has unique y0
    # determined by uA + y0*vA = 0 and uB + y0*vB = 0, so x0 is a root of
    # gcd(nA', nB', uA'*vB' - vA'*uB')!
    g_both = poly_gcd(poly_gcd(uA, vA, p), poly_gcd(uB, vB, p), p)
    common_zeros = 2 * (len(g_both) - 1) if g_both else 0
    # Divide out g_both if nontrivial
    def poly_div_exact(f, g):
        f = poly_trim(f, p)
        if not f:
            return []
        dg = len(g) - 1
        inv_lc = pow(g[-1], -1, p)
        q = [0] * (len(f) - dg)
        while len(f) - 1 >= dg and f:
            coef = (f[-1] * inv_lc) % p
            shift = len(f) - 1 - dg
            q[shift] = coef
            for i in range(dg + 1):
                f[shift + i] = (f[shift + i] - coef * g[i]) % p
            f = poly_trim(f, p)
        return poly_trim(q, p)

    if len(g_both) > 1:
        uA = poly_div_exact(uA, g_both)
        vA = poly_div_exact(vA, g_both)
        uB = poly_div_exact(uB, g_both)
        vB = poly_div_exact(vB, g_both)
        nA = poly_sub(poly_mul(uA, uA, p), poly_mul(fE, poly_mul(vA, vA, p), p), p)
        nB = poly_sub(poly_mul(uB, uB, p), poly_mul(fE, poly_mul(vB, vB, p), p), p)

    cross = poly_sub(poly_mul(uA, vB, p), poly_mul(vA, uB, p), p)
    g_single = poly_gcd(poly_gcd(nA, nB, p), cross, p)
    # Also check 2-torsion common zeros (y=0, fE(x)=0, uA(x)=uB(x)=0) already in g_single
    # since cross = uA*vB - vA*uB vanishes when uA=uB=0, and nA=uA^2-fE*vA^2 vanishes too.
    # For squarefree or general multiplicity, upper bound on common zeros is deg(g_single) + common_zeros
    # (and exact when g_single is squarefree).
    extra = (len(g_single) - 1) if g_single else 0
    return max(dA, dB) - common_zeros - extra


def find_min_rational_deg(pts, vals, a: int, b: int, p: int, max_D: int, x_only: bool = False):
    """
    Find the minimal D <= max_D such that there exist A, B in L(D*O) (or F_p[x]_{<=D/2} if x_only)
    with B(Q) != 0 and A(Q) = vals[i] * B(Q) for all Q in pts.
    Returns (D_basis, exact_deg_E) or None.
    """
    rng = random.Random(12345 + p + len(pts))
    step = 2 if x_only else 1
    start = 2
    for D in range(start, max_D + 1, step):
        if x_only:
            specs = [(i, 0) for i in range(D // 2 + 1)]
        else:
            specs = rr_basis_specs(D)
        dim = len(specs)
        rows = []
        evals = [eval_rr_basis(pt, specs, p) for pt in pts]
        for ev, val in zip(evals, vals):
            # A(Q) - val * B(Q) = 0
            row = ev + [(-val * e) % p for e in ev]
            rows.append(row)
        ns = nullspace_fp(rows, 2 * dim, p)
        if not ns:
            continue
        # Search basis vectors and random linear combinations for B non-vanishing on all pts
        candidates = list(ns)
        for _ in range(min(20, 4 * len(ns))):
            comb = [0] * (2 * dim)
            for vec in ns:
                c = rng.randrange(1, p)
                for j in range(2 * dim):
                    comb[j] = (comb[j] + c * vec[j]) % p
            candidates.append(comb)
        for vec in candidates:
            A_c = vec[:dim]
            B_c = vec[dim:]
            ok = True
            for ev, val in zip(evals, vals):
                bval = sum(c * e for c, e in zip(B_c, ev)) % p
                if bval == 0:
                    ok = False
                    break
                aval = sum(c * e for c, e in zip(A_c, ev)) % p
                if aval != (val * bval) % p:
                    ok = False
                    break
            if ok:
                uA, vA = rr_coeffs_to_uv(A_c, specs, p)
                uB, vB = rr_coeffs_to_uv(B_c, specs, p)
                degE = exact_rational_degree_on_E(uA, vA, uB, vB, a, b, p)
                return D, degE
    return None


def eval_bivariate_H(coeffs, specs, k: int, pt, Tval: int, p: int) -> int:
    ev = eval_rr_basis(pt, specs, p)
    dim = len(specs)
    total = 0
    tpow = 1
    for j in range(k + 1):
        fj = sum(coeffs[j * dim + idx] * ev[idx] for idx in range(dim)) % p
        total = (total + fj * tpow) % p
        tpow = (tpow * Tval) % p
    return total


def sylvester_resultant_fp(A_poly, B_poly, k: int, p: int) -> int:
    """Exact determinant of the 2k x 2k Sylvester matrix of degree-<=k polynomials over F_p."""
    # A_poly, B_poly are length k+1 lists [a_0, ..., a_k]
    n = 2 * k
    mat = [[0] * n for _ in range(n)]
    for i in range(k):
        for j in range(k + 1):
            mat[i][i + j] = A_poly[k - j] % p
    for i in range(k):
        for j in range(k + 1):
            mat[k + i][i + j] = B_poly[k - j] % p
    # Exact Gaussian elimination determinant mod p
    det = 1
    for col in range(n):
        piv = None
        for row in range(col, n):
            if mat[row][col] != 0:
                piv = row
                break
        if piv is None:
            return 0
        if piv != col:
            mat[col], mat[piv] = mat[piv], mat[col]
            det = (-det) % p
        pv = mat[col][col]
        det = (det * pv) % p
        inv_pv = pow(pv, -1, p)
        for row in range(col + 1, n):
            if mat[row][col] != 0:
                fac = (mat[row][col] * inv_pv) % p
                for j in range(col, n):
                    mat[row][j] = (mat[row][j] - fac * mat[col][j]) % p
    return det


def shift_poly_T(poly, s: int, p: int):
    """Given poly(T) = sum_{j=0}^k c_j T^j, return coefficients of poly(T + s) mod p."""
    k = len(poly) - 1
    out = [0] * (k + 1)
    # Precompute binomials
    binom = [[0] * (k + 1) for _ in range(k + 1)]
    for i in range(k + 1):
        binom[i][0] = 1
        for j in range(1, i + 1):
            binom[i][j] = (binom[i - 1][j - 1] + binom[i - 1][j]) % p
    for j in range(k + 1):
        cj = poly[j] % p
        if cj == 0:
            continue
        spow = 1
        for m in range(j, -1, -1):
            out[m] = (out[m] + cj * binom[j][m] * spow) % p
            spow = (spow * s) % p
    return out


def find_min_bivariate_D(pts, vals, k: int, p: int, max_D: int):
    """
    Find minimal D <= max_D such that a nonzero H(Q, T) = sum_{j=0}^k f_j(Q) T^j
    with f_j in L(D*O) and f_k not identically zero on pts vanishes on all (pts[i], vals[i]).
    Returns (D_min, coeffs, specs) or None.
    """
    for D in range(0, max_D + 1):
        specs = rr_basis_specs(D)
        dim = len(specs)
        ncols = (k + 1) * dim
        rows = []
        for pt, val in zip(pts, vals):
            ev = eval_rr_basis(pt, specs, p)
            row = []
            tpow = 1
            for j in range(k + 1):
                for e in ev:
                    row.append((e * tpow) % p)
                tpow = (tpow * val) % p
            rows.append(row)
        ns = nullspace_fp(rows, ncols, p)
        if not ns:
            continue
        # Prefer a vector whose leading T^k coefficient f_k is nonzero
        for vec in ns:
            if any(c != 0 for c in vec[k * dim:]):
                return D, vec, specs
        # Even if leading coeff is 0, degree is strictly smaller (< k), skip for exact T-degree k
    return None


# ============================================================================
# 3. Deterministic Curve Suite Spanning All Regimes
# ============================================================================

def build_curve_suite():
    """
    Construct 14 verified curves spanning all prime-field regimes:
    - General prime-order (h=1, r<p)
    - General prime-order (h=1, r>p, negative trace, testing Hasse r < 2p)
    - Anomalous (r=p, h=1, t=1)
    - Cofactor h > 1 (h in {2, 3, 4, 6})
    - MOV k=1 (r | p-1)
    - CM j=0 and j=1728
    """
    targets = [
        ("general_r_lt_p_1", 29, 1, 1),     # check exact #E
        ("general_r_lt_p_2", 37, 2, 3),
        ("general_r_lt_p_3", 67, 1, 2),
        ("general_r_gt_p_1", 19, 1, 1),
        ("general_r_gt_p_2", 31, 1, 1),
        ("general_r_gt_p_3", 43, 1, 1),
        ("anomalous_1", 19, 1, 1),
        ("anomalous_2", 29, 1, 1),
        ("cofactor_h2", 37, 1, 1),
        ("cofactor_h3", 43, 1, 1),
        ("cofactor_h4", 53, 1, 1),
        ("mov_k1_1", 23, 1, 1),
        ("mov_k1_2", 43, 1, 1),
        ("cm_j0_j1728", 37, 0, 1),
    ]
    # Deterministically search clean small curves for each exact regime specification
    def find_curve(pred, p_list, a_range=range(0, 15), b_range=range(1, 20)):
        for p in p_list:
            for a in a_range:
                for b in b_range:
                    if (4 * a * a * a + 27 * b * b) % p == 0:
                        continue
                    pts = curve_points(a, b, p)
                    N = len(pts)
                    facs = factor_int(N)
                    r = max(facs.keys())
                    h = N // r
                    if pred(p, a, b, N, r, h):
                        G, _, _ = find_generator_of_order(a, b, p, r)
                        return {
                            "p": p, "a": a, "b": b, "N": N, "r": r, "h": h,
                            "P": G, "k_mov": embedding_degree(p, r),
                            "trace": p + 1 - N,
                        }
        raise RuntimeError("Curve search failed")

    suite = []
    specs = [
        ("general_r_lt_p_1", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 1 and r < p and r >= 13 and embedding_degree(p, r) >= 3, [19, 23, 29]),
        ("general_r_lt_p_2", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 1 and r < p and r >= 23 and embedding_degree(p, r) >= 3, [29, 31, 37]),
        ("general_r_lt_p_3", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 1 and r < p and r >= 31 and embedding_degree(p, r) >= 3, [37, 41, 43]),
        ("general_r_gt_p_1", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 1 and r > p and r >= 19, [17, 19, 23]),
        ("general_r_gt_p_2", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 1 and r > p and r >= 29, [23, 29, 31]),
        ("general_r_gt_p_3", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 1 and r > p and r >= 37, [31, 37, 41]),
        ("anomalous_1", lambda p, a, b, N, r, h: h == 1 and r == p, [19, 23]),
        ("anomalous_2", lambda p, a, b, N, r, h: h == 1 and r == p, [29, 31]),
        ("cofactor_h2", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 2 and r >= 13, [29, 31, 37]),
        ("cofactor_h3", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 3 and r >= 11, [31, 37, 41]),
        ("cofactor_h4", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 4 and r >= 11, [41, 43, 47]),
        ("mov_k1_1", lambda p, a, b, N, r, h: r >= 11 and (p - 1) % r == 0, [23, 47, 67, 89]),
        ("mov_k1_2", lambda p, a, b, N, r, h: r >= 13 and (p - 1) % r == 0, [53, 79, 103, 131]),
        ("cm_j0_prime", lambda p, a, b, N, r, h: a == 0 and h == 1 and r >= 19 and r != p and p % 3 == 1, [19, 31, 37, 43]),
        ("cm_j1728_h2", lambda p, a, b, N, r, h: b == 0 and r >= 7 and r != p and p % 4 == 1, [29, 37, 41]),
    ]
    for label, pred, plist in specs:
        b_rng = range(0, 15) if "j1728" in label else range(1, 20)
        a_rng = range(1, 15) if "j1728" in label else range(0, 15)
        c = find_curve(pred, plist, a_rng, b_rng)
        c["label"] = label
        suite.append(c)
    # Also add p=67, r=11 (k_MOV=1 or exact Padé equality witness)
    return suite


# ============================================================================
# 4. Calibrated Classical Baselines (BSGS + Negation-Map DP Pollard Rho)
# ============================================================================

def count_points_bsgs_random_curve(bits: int, rng: random.Random):
    """Generate a deterministic prime-order curve of target bit-length using BSGS point counting."""
    lo = 1 << (bits - 1)
    hi = (1 << bits) - 1
    while True:
        p = rng.randrange(lo | 1, hi, 2)
        if not is_prime(p):
            continue
        for _ in range(40):
            a = rng.randrange(1, p)
            b = rng.randrange(1, p)
            if (4 * a * a * a + 27 * b * b) % p == 0:
                continue
            # Pick a random point P
            P = None
            for _ in range(30):
                x = rng.randrange(0, p)
                rhs = (x * x * x + a * x + b) % p
                y = tonelli_shanks(rhs, p)
                if y is not None and y != 0:
                    P = (x, y)
                    break
            if P is None:
                continue
            # BSGS in Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]
            bound = int(2 * math.isqrt(p)) + 2
            m = math.isqrt(2 * bound) + 1
            baby = {}
            cur = None
            for j in range(m):
                if cur not in baby:
                    baby[cur] = j
                cur = ec_add(cur, P, a, p)
            step = ec_mul(m, P, a, p)
            neg_step = ec_neg(step, p)
            start_exp = p + 1 - bound
            giant = ec_mul(start_exp, P, a, p)
            matches = []
            for i in range(2 * m + 2):
                if giant in baby:
                    cand = start_exp + i * m - baby[giant]
                    if p + 1 - bound <= cand <= p + 1 + bound and ec_mul(cand, P, a, p) is None:
                        matches.append(cand)
                giant = ec_add(giant, step, a, p)
            # Also check negative baby step direction: giant + baby[j] = O => start_exp + i*m + j
            if not matches:
                giant = ec_mul(start_exp, P, a, p)
                for i in range(2 * m + 2):
                    neg_g = ec_neg(giant, p)
                    if neg_g in baby:
                        cand = start_exp + i * m + baby[neg_g]
                        if p + 1 - bound <= cand <= p + 1 + bound and ec_mul(cand, P, a, p) is None:
                            matches.append(cand)
                    giant = ec_add(giant, step, a, p)
            # Keep only unique prime order matching Hasse bound
            prime_matches = sorted(set(c for c in matches if is_prime(c) and c > (p // 2)))
            if len(prime_matches) == 1:
                r = prime_matches[0]
                if ec_mul(r, P, a, p) is None:
                    # Verify a second random point also has order r (rules out divisor ambiguity)
                    ok2 = True
                    for _ in range(3):
                        x2 = rng.randrange(0, p)
                        y2 = tonelli_shanks((x2 * x2 * x2 + a * x2 + b) % p, p)
                        if y2 is not None and ec_mul(r, (x2, y2), a, p) is not None:
                            ok2 = False
                            break
                    if ok2:
                        return p, a, b, r, P


def solve_bsgs(P, Q, a: int, p: int, r: int):
    m = math.isqrt(r) + 1
    baby = {}
    cur = None
    ops = 0
    for j in range(m):
        baby[cur] = j
        cur = ec_add(cur, P, a, p)
        ops += 1
    neg_mP = ec_neg(cur, p)
    giant = Q
    for i in range(m + 2):
        if giant in baby:
            n = (i * m + baby[giant]) % r
            return n, ops, len(baby)
        giant = ec_add(giant, neg_mP, a, p)
        ops += 1
    raise RuntimeError("BSGS failed")


def solve_neg_rho(P, Q, a: int, p: int, r: int, rng: random.Random):
    """Negation-map Teske 32-adding walk with distinguished points and deterministic 2-cycle escape."""
    num_branches = 32
    ops = 0
    branches = []
    for _ in range(num_branches):
        u = rng.randrange(1, r)
        v = rng.randrange(1, r)
        R = ec_add(ec_mul(u, P, a, p), ec_mul(v, Q, a, p), a, p)
        ops += u.bit_length() + v.bit_length() + 1
        branches.append((R, u, v))

    dp_bits = max(1, (r.bit_length() // 2) - 4)
    dp_mask = (1 << dp_bits) - 1
    dp_table = {}

    def mix(x: int) -> int:
        return ((x * 2654435761) >> 16) & (num_branches - 1)

    def canon(pt, alpha, beta):
        if pt is None:
            return None, alpha, beta, False
        if pt[1] > p - pt[1]:
            return (pt[0], p - pt[1]), (-alpha) % r, (-beta) % r, True
        return pt, alpha, beta, False

    while True:
        alpha = rng.randrange(1, r)
        beta = rng.randrange(1, r)
        X = ec_add(ec_mul(alpha, P, a, p), ec_mul(beta, Q, a, p), a, p)
        ops += alpha.bit_length() + beta.bit_length() + 1
        X, alpha, beta, _ = canon(X, alpha, beta)
        step_cap = 20 * (1 << dp_bits) + 64
        for _ in range(step_cap):
            if X is None:
                break
            if (X[0] & dp_mask) == 0:
                if X in dp_table:
                    a0, b0 = dp_table[X]
                    db = (beta - b0) % r
                    if db != 0:
                        n = ((a0 - alpha) * pow(db, -1, r)) % r
                        return n, ops, len(dp_table)
                    else:
                        break
                dp_table[X] = (alpha, beta)
            idx = mix(X[0])
            R_i, u_i, v_i = branches[idx]
            Y = ec_add(X, R_i, a, p)
            ops += 1
            a_next = (alpha + u_i) % r
            b_next = (beta + v_i) % r
            Y, a_next, b_next, flipped = canon(Y, a_next, b_next)
            # Deterministic 2-cycle escape (depends only on X): if flipped and mix(Y[0]) == idx,
            # then Y -> canon(Y + R_i) = X would form a 2-cycle; instead take branch (idx+1)%L.
            if Y is not None and flipped and mix(Y[0]) == idx:
                idx2 = (idx + 1) & (num_branches - 1)
                R_2, u_2, v_2 = branches[idx2]
                Y = ec_add(X, R_2, a, p)
                ops += 1
                a_next = (alpha + u_2) % r
                b_next = (beta + v_2) % r
                Y, a_next, b_next, _ = canon(Y, a_next, b_next)
            X, alpha, beta = Y, a_next, b_next


def ols_slope_ci(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = my - slope * mx
    sse = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    se = math.sqrt(sse / ((n - 2) * sxx)) if n > 2 else 0.0
    return slope, 1.96 * se


# ============================================================================
# 5. Main Exhaustive Verification Driver
# ============================================================================

def main():
    t0 = time.perf_counter()
    suite = build_curve_suite()
    rng = random.Random(20261214)

    # Sanity check Hasse r < 2*p on every curve
    hasse_lt_2p_ok = all(c["r"] < 2 * c["p"] for c in suite)

    # ------------------------------------------------------------------------
    # SUITE 1: Theorem 1 — Rational & Polynomial Interpolation of log_P(Q)
    # ------------------------------------------------------------------------
    thm1_full_checks = 0
    thm1_full_violations = 0
    thm1_exact_sharp_curves = []
    thm1_subset_checks = 0
    thm1_subset_violations = 0
    thm1_rows = []

    for c in suite:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        pts = [ec_mul(n, P, a, p) for n in range(1, r)]
        vals = [n % p for n in range(1, r)]
        # Verify exact polynomial degree <= r
        # Compute exact minimal rational degree
        res = find_min_rational_deg(pts, vals, a, b, p, max_D=(r + 3) // 2 + 2)
        assert res is not None, f"Padé failed on {c['label']}"
        D_basis, degE = res
        lb = (r - 1) // 2
        thm1_full_checks += 1
        if degE < lb:
            thm1_full_violations += 1
        if degE == lb:
            thm1_exact_sharp_curves.append(f"{c['label']}(p={p},r={r},D={degE})")
        thm1_rows.append({
            "label": c["label"], "p": p, "r": r, "h": c["h"], "k_mov": c["k_mov"],
            "D_basis": D_basis, "D_exact": degE, "lb_full": lb,
        })

    # Subset tests on 6 diverse curves (including r<p, r>p, r=p, h=2, mov k=1, cm j=0)
    subset_curves = [suite[0], suite[3], suite[6], suite[8], suite[11], suite[13]]
    for c in subset_curves:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        all_pts = {n: ec_mul(n, P, a, p) for n in range(1, r)}
        for density in (0.4, 0.6, 0.8):
            M = max(4, int(round(density * (r - 1))))
            if M >= r - 1:
                M = r - 2
            for _ in range(3):
                S = sorted(rng.sample(range(1, r), M))
                S_set = set(S)
                max_rs = max(sum(1 for n in S if (n + s) in S_set) for s in range(1, r - 1))
                lb_max = (max_rs + 1) // 2
                lb_avg = (M * (M - 1) + 4 * (r - 2) - 1) // (4 * (r - 2))
                pts_S = [all_pts[n] for n in S]
                vals_S = [n % p for n in S]
                res = find_min_rational_deg(pts_S, vals_S, a, b, p, max_D=(M + 4) // 2 + 3)
                assert res is not None
                _, degE = res
                thm1_subset_checks += 1
                if degE < lb_max or degE < lb_avg:
                    thm1_subset_violations += 1

    # ------------------------------------------------------------------------
    # SUITE 2: Theorem 2 — Implicit Bivariate Algebraic Relations H(Q, n) = 0
    # ------------------------------------------------------------------------
    thm2_checks = 0
    thm2_violations = 0
    thm2_sylvester_verified = 0
    thm2_tradeoff_rows = []

    biv_curves = [suite[0], suite[3], suite[6], suite[8], suite[11]]  # r<p, r>p, r=p, h=2, mov k=1
    for c in biv_curves:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        pts = [ec_mul(n, P, a, p) for n in range(1, r)]
        vals = [n % p for n in range(1, r)]
        ks = sorted(set([1, 2, 3, max(2, math.isqrt(r))]))
        for k in ks:
            max_D = r // k + 4
            res = find_min_bivariate_D(pts, vals, k, p, max_D=max_D)
            assert res is not None, f"Bivariate failed on {c['label']} k={k}"
            D_min, coeffs, specs = res
            dim = len(specs)
            # Verify H([n]P, n mod p) = 0 for all n in 1..r-1
            for pt, val in zip(pts, vals):
                assert eval_bivariate_H(coeffs, specs, k, pt, val, p) == 0
            # Verify general Theorem 2 barrier: D + 2*k + 2*sqrt((r-2)*k*D) >= r - 1
            rhs_bound = D_min + 2 * k + 2.0 * math.sqrt((r - 2) * k * D_min)
            thm2_checks += 1
            if rhs_bound + 1e-9 < r - 1:
                thm2_violations += 1
            # Verify Sylvester resultant R_1([n]P) = 0 for all n in 1..r-2
            sylv_all_zero_on_S1 = True
            for n in range(1, r - 1):
                Q0 = pts[n - 1]
                Q1 = pts[n]
                ev0 = eval_rr_basis(Q0, specs, p)
                ev1 = eval_rr_basis(Q1, specs, p)
                A_poly = [sum(coeffs[j * dim + i] * ev0[i] for i in range(dim)) % p for j in range(k + 1)]
                B_raw = [sum(coeffs[j * dim + i] * ev1[i] for i in range(dim)) % p for j in range(k + 1)]
                B_shift = shift_poly_T(B_raw, 1, p)
                if sylvester_resultant_fp(A_poly, B_shift, k, p) != 0:
                    sylv_all_zero_on_S1 = False
                    break
            assert sylv_all_zero_on_S1
            thm2_sylvester_verified += 1
            thm2_tradeoff_rows.append({
                "label": c["label"], "p": p, "r": r, "k": k, "D_min": D_min,
                "kD": k * D_min, "irred_lb": (r - 1) // 2,
                "general_rhs": round(rhs_bound, 2), "M_full": r - 1,
            })

    # ------------------------------------------------------------------------
    # SUITE 3: Theorem 3 — Rational Scalar-Inversion Barrier x([s/t]Q)
    # ------------------------------------------------------------------------
    thm3_checks = 0
    thm3_violations = 0
    thm3_sharp_mul2_deg = None

    inv_curves = [suite[0], suite[1], suite[3], suite[6], suite[8], suite[13]]
    for c in inv_curves:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        pts = [ec_mul(n, P, a, p) for n in range(1, r)]
        for (s_num, t_den) in [(1, 2), (1, 3), (2, 3)]:
            if r <= 2 * s_num * s_num + 2:
                continue
            m_scalar = (s_num * pow(t_den, -1, r)) % r
            # Only need half the points because x([m]Q) is even; use all r-1 points to check exact x-only deg
            vals = [ec_mul((n * m_scalar) % r, P, a, p)[0] for n in range(1, r)]
            # For even functions, deduplicate by x-coordinate (each x appears twice: Q and -Q)
            seen_x = {}
            u_pts, u_vals = [], []
            for pt, v in zip(pts, vals):
                if pt[0] not in seen_x:
                    seen_x[pt[0]] = v
                    u_pts.append(pt)
                    u_vals.append(v)
            res = find_min_rational_deg(u_pts, u_vals, a, b, p, max_D=r + 4, x_only=True)
            assert res is not None
            _, degE = res
            lb = ((r - 1) - 2 * s_num * s_num + t_den * t_den - 1) // (t_den * t_den)
            thm3_checks += 1
            if degE < lb:
                thm3_violations += 1
        # Contrast: exact multiplication-by-2 (s=2, t=1, t|s) has exact degree 8 = 2*2^2
        if thm3_sharp_mul2_deg is None and r >= 19:
            vals2 = [ec_mul((2 * n) % r, P, a, p)[0] for n in range(1, r)]
            seen_x, u_pts, u_vals = {}, [], []
            for pt, v in zip(pts, vals2):
                if pt[0] not in seen_x:
                    seen_x[pt[0]] = v
                    u_pts.append(pt)
                    u_vals.append(v)
            res2 = find_min_rational_deg(u_pts, u_vals, a, b, p, max_D=16, x_only=True)
            assert res2 is not None
            thm3_sharp_mul2_deg = res2[1]

    # ------------------------------------------------------------------------
    # SUITE 4: Theorem 4 — Modular Residues n mod m & Multiplicative Characters
    # ------------------------------------------------------------------------
    thm4_mod_checks = 0
    thm4_mod_violations = 0
    thm4_char_checks = 0
    thm4_char_violations = 0

    # Sweep ALL moduli m in 2..r-1 across 4 diverse curves (r in 11..19)
    mod_curves = [c for c in suite if 11 <= c["r"] <= 19][:4]
    for c in mod_curves:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        pts = [ec_mul(n, P, a, p) for n in range(1, r)]
        lb_uniform = (r - 2 - math.isqrt(r - 1) + 1) // 2
        for m in range(2, r):
            vals = [(n % m) % p for n in range(1, r)]
            res = find_min_rational_deg(pts, vals, a, b, p, max_D=(r + 3) // 2 + 2)
            assert res is not None
            _, degE = res
            hits_m = (r - 1 - m) if m <= r - 2 else 0
            hits_1 = (r - 2) - (r - 1) // m
            lb_exact = (max(hits_m, hits_1) + 1) // 2
            thm4_mod_checks += 1
            if degE < lb_exact or degE < lb_uniform:
                thm4_mod_violations += 1

    # Multiplicative characters alpha^n on MOV k=1 curves (root of unity) and general curves
    for c in [suite[0], suite[3], suite[11], suite[12]]:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        pts = [ec_mul(n, P, a, p) for n in range(1, r)]
        # Pick non-trivial alpha in F_p^*: if r | p-1, pick primitive r-th root of unity; else alpha=2
        if (p - 1) % r == 0:
            alpha = None
            for g in range(2, p):
                cand = pow(g, (p - 1) // r, p)
                if cand != 1:
                    alpha = cand
                    break
            assert alpha is not None and pow(alpha, r, p) == 1
        else:
            alpha = 2
        vals = [pow(alpha, n, p) for n in range(1, r)]
        res = find_min_rational_deg(pts, vals, a, b, p, max_D=(r + 3) // 2 + 3)
        assert res is not None
        _, degE = res
        lb = (r - 1) // 2
        thm4_char_checks += 1
        if degE < lb:
            thm4_char_violations += 1
        # Subset check with cyclic-diff bound when alpha^r == 1
        if pow(alpha, r, p) == 1:
            M = max(4, (2 * (r - 1)) // 3)
            S = sorted(rng.sample(range(1, r), M))
            S_set = set(S)
            max_cyc = max(sum(1 for n in S if ((n + s) % r) in S_set) for s in range(1, r))
            lb_cyc = (max_cyc + 1) // 2
            pts_S = [pts[n - 1] for n in S]
            vals_S = [vals[n - 1] for n in S]
            res_S = find_min_rational_deg(pts_S, vals_S, a, b, p, max_D=(M + 4) // 2 + 3)
            assert res_S is not None
            thm4_char_checks += 1
            if res_S[1] < lb_cyc:
                thm4_char_violations += 1

    # ------------------------------------------------------------------------
    # SUITE 5: Calibrated Classical Baselines (BSGS & Negation-Map Rho, 16..24b)
    # ------------------------------------------------------------------------
    baseline_rng = random.Random(20260001)
    bit_sizes = [16, 18, 20, 22, 24]
    trials_per_size = 16
    bsgs_log_r, bsgs_log_ops = [], []
    rho_log_r, rho_log_ops = [], []
    baseline_rows = []
    total_solves = 0
    verified_solves = 0

    for bits in bit_sizes:
        bsgs_ratios = []
        rho_ratios = []
        bsgs_mem = []
        rho_mem = []
        t_b = time.perf_counter()
        for _ in range(trials_per_size):
            p, a, b, r, P = count_points_bsgs_random_curve(bits, baseline_rng)
            secret = baseline_rng.randrange(1, r)
            Q = ec_mul(secret, P, a, p)

            n_bsgs, ops_bsgs, mem_bsgs = solve_bsgs(P, Q, a, p, r)
            total_solves += 1
            if n_bsgs == secret and ec_mul(n_bsgs, P, a, p) == Q:
                verified_solves += 1
            bsgs_ratios.append(ops_bsgs / math.sqrt(r))
            bsgs_mem.append(mem_bsgs)
            bsgs_log_r.append(math.log2(r))
            bsgs_log_ops.append(math.log2(ops_bsgs))

            n_rho, ops_rho, mem_rho = solve_neg_rho(P, Q, a, p, r, baseline_rng)
            total_solves += 1
            if n_rho == secret and ec_mul(n_rho, P, a, p) == Q:
                verified_solves += 1
            rho_ratios.append(ops_rho / math.sqrt(r))
            rho_mem.append(mem_rho)
            rho_log_r.append(math.log2(r))
            rho_log_ops.append(math.log2(ops_rho))
        dt_b = time.perf_counter() - t_b
        baseline_rows.append({
            "bits": bits,
            "trials": trials_per_size,
            "bsgs_mean_ops_over_sqrt_r": round(sum(bsgs_ratios) / len(bsgs_ratios), 4),
            "rho_mean_ops_over_sqrt_r": round(sum(rho_ratios) / len(rho_ratios), 4),
            "bsgs_mean_mem": round(sum(bsgs_mem) / len(bsgs_mem), 1),
            "rho_mean_dp_mem": round(sum(rho_mem) / len(rho_mem), 1),
            "elapsed_s": round(dt_b, 3),
        })

    bsgs_slope, bsgs_ci = ols_slope_ci(bsgs_log_r, bsgs_log_ops)
    rho_slope, rho_ci = ols_slope_ci(rho_log_r, rho_log_ops)

    elapsed = time.perf_counter() - t0
    ok = (
        hasse_lt_2p_ok
        and thm1_full_violations == 0
        and thm1_subset_violations == 0
        and thm2_violations == 0
        and thm2_sylvester_verified == thm2_checks
        and thm3_violations == 0
        and thm3_sharp_mul2_deg == 8
        and thm4_mod_violations == 0
        and thm4_char_violations == 0
        and verified_solves == total_solves
    )

    summary = {
        "ok": ok,
        "curves_tested": len(suite),
        "hasse_r_lt_2p_all_ok": hasse_lt_2p_ok,
        "thm1_full_checks": thm1_full_checks,
        "thm1_full_violations": thm1_full_violations,
        "thm1_exact_sharp_count": len(thm1_exact_sharp_curves),
        "thm1_subset_checks": thm1_subset_checks,
        "thm1_subset_violations": thm1_subset_violations,
        "thm2_bivariate_checks": thm2_checks,
        "thm2_bivariate_violations": thm2_violations,
        "thm2_sylvester_verified": thm2_sylvester_verified,
        "thm3_inversion_checks": thm3_checks,
        "thm3_inversion_violations": thm3_violations,
        "thm3_mul2_exact_deg": thm3_sharp_mul2_deg,
        "thm4_mod_checks": thm4_mod_checks,
        "thm4_mod_violations": thm4_mod_violations,
        "thm4_char_checks": thm4_char_checks,
        "thm4_char_violations": thm4_char_violations,
        "baseline_total_solves": total_solves,
        "baseline_verified_solves": verified_solves,
        "bsgs_slope": round(bsgs_slope, 4),
        "rho_slope": round(rho_slope, 4),
    }

    # Print detailed diagnostics to stderr for inspection and clean JSON to stdout
    sys.stderr.write("=== Suite 1 (Theorem 1 Full-Subgroup) ===\n")
    for row in thm1_rows:
        sys.stderr.write(json.dumps(row) + "\n")
    sys.stderr.write(f"Exact sharp D=(r-1)/2 curves: {thm1_exact_sharp_curves}\n")
    sys.stderr.write("=== Suite 2 (Theorem 2 Bivariate Tradeoff) ===\n")
    for row in thm2_tradeoff_rows:
        sys.stderr.write(json.dumps(row) + "\n")
    sys.stderr.write("=== Suite 5 (Calibrated Baselines) ===\n")
    for row in baseline_rows:
        sys.stderr.write(json.dumps(row) + "\n")
    sys.stderr.write(f"BSGS slope={bsgs_slope:.4f} +/- {bsgs_ci:.4f}, Rho slope={rho_slope:.4f} +/- {rho_ci:.4f}, total_s={elapsed:.2f}\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

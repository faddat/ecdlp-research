#!/usr/bin/env python3
"""
Task T-0716: Negation-Involution Parity-Blocked Bivariate Interpolation and
G_6-Anomalous Exact Sharpness Census for D_min(k) on Prime-Field Elliptic Curves.

Pure Python (stdlib only), deterministic. Verifies:
1. Exact negation-involution parity-blocked dimensions dim_even(k, D), dim_odd(k, D)
   under T = n - r/2 and iota(x, y, T) = (x, -y, -T), and unconditional existence
   of a nontrivial H(Q, T) = 0 already at (k+1)D = r - 1 for even k, even D >= 2.
2. Universal anomalous j = 0 eigenvalue law: for every anomalous j = 0 curve
   E_b: y^2 = x^3 + b with #E_b(F_p) = p = 3a^2 - 3a + 1 = 1 (mod 6),
   phi(x, y) = (omega_x * x, y) ALWAYS satisfies lambda = omega_x^2 (mod p)
   (omega_x + lambda = -1 mod p), deterministically forcing a G_6-eigenspace
   dimension of (r - 1)/6 + 1 > (r - 1)/6 and hence exact Theorem 1 sharpness
   D_min(1) = (r - 1)/2 via a mu_3-sparse (x^3-only) rational function:
     - p = 7 (mod 12): iota-odd weight 1 -> F(x, y) = y * A(x^3) / (x * B(x^3))
     - p = 1 (mod 12): iota-even weight 1 -> F(x, y) = A(x^3) / (y * x * B(x^3))
   (Also tests non-anomalous j = 0 curves and confirms both orientations never drop
    below the Theorem 2 irreducible bound k*D >= (r - 1)/2.)
3. Exact F_p census across 36 distinct curves spanning all 6 regimes (general r<p,
   general r>p, cofactor h>1, MOV k=1, non-anomalous CM j=0/j=1728, and anomalous
   j=0 primes p in {7, 19, 37, 61, 127, 271, 331, 397}), checking block dimensions,
   boundary singularity rates vs 1/p, and 0 violations of irreducible k*D >= (r-1)/2.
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
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def ec_mul(k: int, P, a: int, p: int):
    if k == 0 or P is None:
        return None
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
    raise RuntimeError(f"No generator of order {r} on ({p},{a},{b})")


def nullspace_fp(rows, ncols: int, p: int):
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
    return basis, len(pivots)


# ============================================================================
# 2. Exact Parity-Blocked Dimension Formulas & Basis Builders
# ============================================================================

def dim_L_even(D: int) -> int:
    return D // 2 + 1


def dim_L_odd(D: int) -> int:
    return (D - 1) // 2 if D >= 3 else 0


def dim_biv_even(k: int, D: int) -> int:
    """Dimension of iota-even subspace of L(D*O)[T]_{<=k} under (x,y,T)->(x,-y,-T)."""
    n_even_j = k // 2 + 1          # j in {0, 2, ...} <= k
    n_odd_j = (k + 1) // 2         # j in {1, 3, ...} <= k
    return n_even_j * dim_L_even(D) + n_odd_j * dim_L_odd(D)


def dim_biv_odd(k: int, D: int) -> int:
    """Dimension of iota-odd subspace of L(D*O)[T]_{<=k} under (x,y,T)->(x,-y,-T)."""
    n_even_j = k // 2 + 1
    n_odd_j = (k + 1) // 2
    return n_even_j * dim_L_odd(D) + n_odd_j * dim_L_even(D)


def parity_basis(k: int, D: int, parity: int):
    """
    Return list of (x_deg, y_deg, t_deg) spanning the iota-even (parity=0)
    or iota-odd (parity=1) subspace of L(D*O)[T]_{<=k}.
    """
    basis = []
    for t_deg in range(k + 1):
        y_deg = (t_deg + parity) % 2
        if y_deg == 0:
            for x_deg in range(D // 2 + 1):
                basis.append((x_deg, 0, t_deg))
        else:
            if D >= 3:
                for x_deg in range((D - 3) // 2 + 1):
                    basis.append((x_deg, 1, t_deg))
    return basis


def eval_parity_block(pts_half, T_half, basis, p: int):
    rows = []
    for (x, y), Tv in zip(pts_half, T_half):
        row = []
        for x_deg, y_deg, t_deg in basis:
            v = pow(x, x_deg, p)
            if y_deg == 1:
                v = (v * y) % p
            if t_deg > 0:
                v = (v * pow(Tv, t_deg, p)) % p
            row.append(v)
        rows.append(row)
    return rows


def find_cube_root_mod_p(p: int) -> int:
    assert (p - 1) % 3 == 0
    for g in range(2, p):
        w = pow(g, (p - 1) // 3, p)
        if w != 1:
            assert (w * w + w + 1) % p == 0
            return w
    raise RuntimeError("No cube root")


# ============================================================================
# 3. Main Exhaustive Verification & Census
# ============================================================================

def main():
    t0 = time.perf_counter()

    # ------------------------------------------------------------------------
    # PART A: Verify Parity-Blocked Dimension Identities on All (k, D) <= 30
    # ------------------------------------------------------------------------
    dim_id_checks = 0
    for k in range(0, 25):
        for D in range(1, 31):
            de = dim_biv_even(k, D)
            do = dim_biv_odd(k, D)
            assert de + do == (k + 1) * D
            expected_excess = 0 if (k % 2 == 1) else (1 if (D % 2 == 1) else (2 if D >= 2 else 1))
            assert de - do == expected_excess
            assert len(parity_basis(k, D, 0)) == de
            assert len(parity_basis(k, D, 1)) == do
            dim_id_checks += 1

    # ------------------------------------------------------------------------
    # PART B: Anomalous j = 0 Universal Eigenvalue Law & Exact D=(r-1)/2 Sharpness
    #         All primes p = 3a^2 - 3a + 1 <= 400: {7, 19, 37, 61, 127, 271, 331, 397}
    # ------------------------------------------------------------------------
    anom_j0_primes = []
    for a_idx in range(2, 16):
        p = 3 * a_idx * a_idx - 3 * a_idx + 1
        if p <= 400 and is_prime(p):
            anom_j0_primes.append((a_idx, p))

    anom_j0_rows = []
    anom_j0_all_lambda_eq_w2 = True
    anom_j0_all_exact_sharp = True
    anom_j0_all_mu3_sparse = True

    for a_idx, p in anom_j0_primes:
        # Find the unique anomalous twist b in 1..p-1 with #E_b(F_p) = p
        b_found = None
        P_found = None
        for b in range(1, p):
            pts = curve_points(0, b, p)
            if len(pts) == p:
                b_found = b
                P_found = pts[1]
                break
        assert b_found is not None, f"No anomalous j=0 twist at p={p}"
        r = p
        w = find_cube_root_mod_p(p)
        phi_P = ((w * P_found[0]) % p, P_found[1])
        # Compute exact discrete log lambda of phi(P) = [lambda]P
        cur = None
        lam = None
        for n in range(1, r):
            cur = ec_add(cur, P_found, 0, p)
            if cur == phi_P:
                lam = n
                break
        assert lam is not None
        is_w2 = (lam == (w * w) % p) and ((w + lam) % p == p - 1)
        if not is_w2:
            anom_j0_all_lambda_eq_w2 = False

        # Build the exact predicted G_6-eigenspace of dimension (r-1)/6 + 1 at D = (r-1)/2
        D = (r - 1) // 2
        m_orb = (r - 1) // 6
        # Pick 1 representative from each of the (r-1)/6 G_6-orbits on <P>\{O}
        seen = set()
        reps = []
        pts_map = {}
        cur = None
        for n in range(1, r):
            cur = ec_add(cur, P_found, 0, p)
            pts_map[n] = cur
        for n in range(1, r):
            if n in seen:
                continue
            orb = {
                n, (r - n) % r,
                (lam * n) % r, (r - (lam * n) % r) % r,
                (lam * lam * n) % r, (r - (lam * lam * n) % r) % r,
            }
            seen.update(orb)
            reps.append((n, pts_map[n]))
        assert len(reps) == m_orb

        if r % 12 == 7:
            # iota-odd weight 1: y * A(x^3) + T * x * B(x^3) = 0
            # x^3 degrees: A has 0..q, B has 0..q where r = 12q + 7, D = 6q + 3
            q = (r - 7) // 12
            A_degs = [3 * j for j in range(q + 1)]          # y * x^{3j}, deg = 6j+3 <= 6q+3 = D
            B_degs = [3 * j + 1 for j in range(q + 1)]      # T * x^{3j+1}, deg = 6j+2 <= 6q+2 < D
            assert len(A_degs) + len(B_degs) == m_orb + 1
            rows = []
            for n, (x, y) in reps:
                row = [(y * pow(x, d, p)) % p for d in A_degs] + [(n * pow(x, d, p)) % p for d in B_degs]
                rows.append(row)
            ns, _ = nullspace_fp(rows, len(A_degs) + len(B_degs), p)
            assert len(ns) >= 1
            vec = ns[0]
            A_c = vec[:len(A_degs)]
            B_c = vec[len(A_degs):]
            # Verify on ALL r - 1 points of <P>\{O}!
            all_valid = True
            for n in range(1, r):
                x, y = pts_map[n]
                num = sum(c * y * pow(x, d, p) for c, d in zip(A_c, A_degs)) % p
                den = sum(c * pow(x, d, p) for c, d in zip(B_c, B_degs)) % p
                if den == 0 or (num + n * den) % p != 0:
                    all_valid = False
                    break
            block_kind = "iota-odd weight-1: F = y*A(x^3)/(x*B(x^3))"
        else:
            # r % 12 == 1: iota-even weight 1: A(x^3) + T * y * x * B(x^3) = 0
            q = (r - 1) // 12
            A_degs = [3 * j for j in range(q + 1)]          # x^{3j}, deg = 6j <= 6q = D
            B_degs = [3 * j + 1 for j in range(q)]          # T * y * x^{3j+1}, deg = 6j+5 <= 6q-1 < D
            assert len(A_degs) + len(B_degs) == m_orb + 1
            rows = []
            for n, (x, y) in reps:
                row = [pow(x, d, p) for d in A_degs] + [(n * y * pow(x, d, p)) % p for d in B_degs]
                rows.append(row)
            ns, _ = nullspace_fp(rows, len(A_degs) + len(B_degs), p)
            assert len(ns) >= 1
            vec = ns[0]
            A_c = vec[:len(A_degs)]
            B_c = vec[len(A_degs):]
            all_valid = True
            for n in range(1, r):
                x, y = pts_map[n]
                num = sum(c * pow(x, d, p) for c, d in zip(A_c, A_degs)) % p
                den = sum(c * y * pow(x, d, p) for c, d in zip(B_c, B_degs)) % p
                if den == 0 or (num + n * den) % p != 0:
                    all_valid = False
                    break
            block_kind = "iota-even weight-1: F = A(x^3)/(y*x*B(x^3))"

        if not all_valid:
            anom_j0_all_exact_sharp = False
            anom_j0_all_mu3_sparse = False

        anom_j0_rows.append({
            "p": p, "b": b_found, "p_mod_12": p % 12, "omega_x": w, "lambda": lam,
            "lambda_eq_w2": is_w2, "D_sharp": D, "m_orbits": m_orb,
            "block_dim": m_orb + 1, "verified_all_r_minus_1_pts": all_valid,
            "block_kind": block_kind,
        })

    # ------------------------------------------------------------------------
    # PART C: 36-Curve Exact F_p Census Across All Regimes (Parity-Blocked & Boundary)
    # ------------------------------------------------------------------------
    # Collect 36 distinct curves spanning all regimes with r in [11, 47]
    census_curves = []
    seen_sig = set()

    def collect_curves(regime, pred, p_list, count, a_rng=range(0, 12), b_rng=range(1, 16)):
        found = 0
        for p in p_list:
            for a in a_rng:
                for b in b_rng:
                    if (4 * a * a * a + 27 * b * b) % p == 0:
                        continue
                    pts = curve_points(a, b, p)
                    N = len(pts)
                    r = max(factor_int(N).keys())
                    h = N // r
                    sig = (p, a, b, r)
                    if sig in seen_sig:
                        continue
                    if pred(p, a, b, N, r, h):
                        G, _, _ = find_generator_of_order(a, b, p, r)
                        seen_sig.add(sig)
                        census_curves.append({
                            "regime": regime, "p": p, "a": a, "b": b, "N": N, "r": r, "h": h, "P": G
                        })
                        found += 1
                        if found >= count:
                            return
        assert found == count, f"Only found {found}/{count} for {regime}"

    collect_curves("general_r_lt_p", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 1 and 13 <= r < p and (p - 1) % r != 0, [19, 23, 29, 31, 37, 41], 8)
    collect_curves("general_r_gt_p", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 1 and p < r <= 43, [17, 19, 23, 29, 31, 37], 6)
    collect_curves("cofactor_h_gt_1", lambda p, a, b, N, r, h: a != 0 and b != 0 and h in (2, 3, 4) and 11 <= r <= 31 and (p - 1) % r != 0, [29, 31, 37, 41, 43], 6)
    collect_curves("mov_k1", lambda p, a, b, N, r, h: r >= 11 and r <= 31 and (p - 1) % r == 0, [23, 47, 53, 67, 79, 89], 5)
    collect_curves("cm_j0_non_anom", lambda p, a, b, N, r, h: a == 0 and r != p and 13 <= r <= 43 and p % 3 == 1, [19, 31, 37, 43, 61], 5, a_rng=range(0, 1))
    collect_curves("cm_j1728", lambda p, a, b, N, r, h: b == 0 and r != p and 11 <= r <= 37 and p % 4 == 1, [29, 37, 41, 53, 61], 3, a_rng=range(1, 15), b_rng=range(0, 1))
    collect_curves("anomalous_general", lambda p, a, b, N, r, h: a != 0 and b != 0 and h == 1 and r == p, [17, 19, 23, 29, 31, 37], 3)

    # Also add anomalous j=0 curves p=19, 37 to census (making 38 curves total!)
    for row in anom_j0_rows:
        if row["p"] in (19, 37):
            p, b = row["p"], row["b"]
            G, N, h = find_generator_of_order(0, b, p, p)
            census_curves.append({"regime": "anomalous_j0", "p": p, "a": 0, "b": b, "N": N, "r": p, "h": 1, "P": G})

    parity_even_guaranteed_checks = 0
    parity_even_guaranteed_passed = 0
    full_vs_parity_nullity_matches = 0
    square_boundary_total = 0
    square_boundary_singular = 0
    square_boundary_expected_sum = 0.0
    non_anom_j0_square_total = 0
    non_anom_j0_square_singular = 0
    irred_bound_checks = 0
    irred_bound_violations = 0

    for c in census_curves:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], c["P"]
        half = (r - 1) // 2
        inv2 = pow(2, -1, p)
        r_half_mod_p = (r * inv2) % p

        pts_half = []
        T_half = []
        cur = None
        for n in range(1, half + 1):
            cur = ec_add(cur, P, a, p)
            pts_half.append(cur)
            T_half.append((n - r_half_mod_p) % p)

        # 1. Check critical square boundary at k = 1, D = (r - 1) // 2 (where dim_even = dim_odd = half)
        D_crit = half
        assert dim_biv_even(1, D_crit) == half and dim_biv_odd(1, D_crit) == half
        b_even = parity_basis(1, D_crit, 0)
        b_odd = parity_basis(1, D_crit, 1)
        ns_e, rank_e = nullspace_fp(eval_parity_block(pts_half, T_half, b_even, p), len(b_even), p)
        ns_o, rank_o = nullspace_fp(eval_parity_block(pts_half, T_half, b_odd, p), len(b_odd), p)

        if c["regime"] != "anomalous_j0":
            square_boundary_total += 2
            square_boundary_expected_sum += 2.0 / p
            if len(ns_e) > 0:
                square_boundary_singular += 1
            if len(ns_o) > 0:
                square_boundary_singular += 1
            if c["regime"] == "cm_j0_non_anom":
                non_anom_j0_square_total += 2
                if len(ns_e) > 0:
                    non_anom_j0_square_singular += 1
                if len(ns_o) > 0:
                    non_anom_j0_square_singular += 1
        else:
            # Anomalous j=0: deterministically singular in the predicted parity block!
            if r % 12 == 7:
                assert len(ns_o) >= 1
            else:
                assert len(ns_e) >= 1

        # 2. Test EVERY even k >= 2 where (k + 1) | (r - 1) and D = (r - 1) // (k + 1) is even >= 2!
        #    (Guaranteed nontrivial iota-even relation at (k + 1) * D = r - 1!)
        for k in (2, 4, 6):
            if (r - 1) % (k + 1) == 0:
                D_eq = (r - 1) // (k + 1)
                if D_eq >= 2 and D_eq % 2 == 0:
                    assert dim_biv_even(k, D_eq) == half + 1
                    b_ev = parity_basis(k, D_eq, 0)
                    ns_ev, _ = nullspace_fp(eval_parity_block(pts_half, T_half, b_ev, p), len(b_ev), p)
                    parity_even_guaranteed_checks += 1
                    # Verify every solution vanishes on ALL r - 1 points (including negative half!)
                    if len(ns_ev) >= 1:
                        vec = ns_ev[0]
                        all_zero = True
                        cur2 = None
                        for n in range(1, r):
                            cur2 = ec_add(cur2, P, a, p)
                            Tv = (n - r_half_mod_p) % p
                            val = 0
                            for coef, (xd, yd, td) in zip(vec, b_ev):
                                if coef == 0:
                                    continue
                                term = (coef * pow(cur2[0], xd, p)) % p
                                if yd == 1:
                                    term = (term * cur2[1]) % p
                                if td > 0:
                                    term = (term * pow(Tv, td, p)) % p
                                val = (val + term) % p
                            if val != 0:
                                all_zero = False
                                break
                        if all_zero:
                            parity_even_guaranteed_passed += 1

        # 3. Verify direct-sum nullity identity: full (r-1)x((k+1)D) nullity == nullity(even) + nullity(odd)
        #    on k = 2, D = max(2, (r - 1) // 3)
        D_test = max(2, (r - 1) // 3)
        be = parity_basis(2, D_test, 0)
        bo = parity_basis(2, D_test, 1)
        nse, _ = nullspace_fp(eval_parity_block(pts_half, T_half, be, p), len(be), p)
        nso, _ = nullspace_fp(eval_parity_block(pts_half, T_half, bo, p), len(bo), p)
        # Full matrix over all r - 1 points using combined basis be + bo
        full_basis = be + bo
        pts_all, T_all = [], []
        cur3 = None
        for n in range(1, r):
            cur3 = ec_add(cur3, P, a, p)
            pts_all.append(cur3)
            T_all.append((n - r_half_mod_p) % p)
        ns_full, _ = nullspace_fp(eval_parity_block(pts_all, T_all, full_basis, p), len(full_basis), p)
        assert len(ns_full) == len(nse) + len(nso)
        full_vs_parity_nullity_matches += 1

        # 4. Check NO curve drops below irreducible Theorem 2 bound k * D >= (r - 1) // 2
        #    for k in {1, 2, 3}: find minimal D_min with nonzero T^k coeff
        for k in (1, 2, 3):
            D_found = None
            for D_try in range(2, (r + 1) // 2 + 3):
                be_t = parity_basis(k, D_try, 0)
                bo_t = parity_basis(k, D_try, 1)
                nse_t, _ = nullspace_fp(eval_parity_block(pts_half, T_half, be_t, p), len(be_t), p)
                nso_t, _ = nullspace_fp(eval_parity_block(pts_half, T_half, bo_t, p), len(bo_t), p)
                has_deg_k = any(
                    any(vec[idx] != 0 for idx, (_, _, td) in enumerate(be_t) if td == k)
                    for vec in nse_t
                ) or any(
                    any(vec[idx] != 0 for idx, (_, _, td) in enumerate(bo_t) if td == k)
                    for vec in nso_t
                )
                if has_deg_k:
                    D_found = D_try
                    break
            assert D_found is not None
            irred_bound_checks += 1
            if k * D_found < half:
                irred_bound_violations += 1

    elapsed = time.perf_counter() - t0
    ok = (
        dim_id_checks == 25 * 30
        and len(anom_j0_rows) == 8
        and anom_j0_all_lambda_eq_w2
        and anom_j0_all_exact_sharp
        and anom_j0_all_mu3_sparse
        and len(census_curves) == 38
        and parity_even_guaranteed_checks > 0
        and parity_even_guaranteed_passed == parity_even_guaranteed_checks
        and full_vs_parity_nullity_matches == len(census_curves)
        and irred_bound_violations == 0
    )

    summary = {
        "ok": ok,
        "dim_identity_checks": dim_id_checks,
        "anom_j0_primes_tested": len(anom_j0_rows),
        "anom_j0_all_lambda_eq_w2": anom_j0_all_lambda_eq_w2,
        "anom_j0_all_exact_sharp": anom_j0_all_exact_sharp,
        "anom_j0_all_mu3_sparse": anom_j0_all_mu3_sparse,
        "census_curves_total": len(census_curves),
        "parity_guaranteed_checks": parity_even_guaranteed_checks,
        "parity_guaranteed_passed": parity_even_guaranteed_passed,
        "full_vs_parity_nullity_matches": full_vs_parity_nullity_matches,
        "square_boundary_total": square_boundary_total,
        "square_boundary_singular": square_boundary_singular,
        "square_boundary_expected_1_over_p": round(square_boundary_expected_sum, 3),
        "non_anom_j0_square_total": non_anom_j0_square_total,
        "non_anom_j0_square_singular": non_anom_j0_square_singular,
        "irred_bound_checks": irred_bound_checks,
        "irred_bound_violations": irred_bound_violations,
    }

    sys.stderr.write("=== Anomalous j = 0 Universal Law (p = 3a^2 - 3a + 1 <= 400) ===\n")
    for row in anom_j0_rows:
        sys.stderr.write(json.dumps(row) + "\n")
    sys.stderr.write(f"Elapsed: {elapsed:.2f}s\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

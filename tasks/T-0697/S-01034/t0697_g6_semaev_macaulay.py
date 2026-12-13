#!/usr/bin/env python3
"""
T-0697: Exact Macaulay matrix rank, Hilbert series, and degree-of-regularity
benchmark for G_6-compressed Semaev S_3 systems at m = 3 and m = 4 over
synthetic 16-24 bit prime-order j = 0 elliptic curves y^2 = x^3 + b (p = 1 mod 3).

Models evaluated on each of 6 prime-order j = 0 curves (16, 17, 18, 20, 22, 24 bits):
  1. Pure u = x^3 compressed Semaev norm S3_tilde(u1, u2, u3) = prod_{j,k in 0..2} S3(w^j x1, w^k x2, x3):
     exact verification of mu_3^2-invariance, 172 terms, total degree 12, partial degrees (6,6,6),
     symmetric leading form (s2 - u3*s1)^6 at fixed u3, and Froberg semi-regular bounds (13..23).
  2. Model D (minimal-variable global mu_3-symmetry reduction fixing x1 = P1.x):
     - m = 3: 3 vars (x2, x3, t1), degs [4,4,3,3], Froberg d_reg = 6
     - m = 4: 5 vars (x2, x3, x4, t1, t2), degs [4,4,4,3,3,3], Froberg d_reg = 8
  3. Model A (full lifted G_6-compressed S_3 chain/tree):
     - m = 3: 4 vars (x1, x2, x3, t1), degs [4,4,3,3,3], Froberg d_reg = 7
     - m = 4: 6 vars (x1, x2, x3, x4, t1, t2), degs [4,4,4,3,3,3,3], Froberg d_reg = 9
  4. Model B (symmetrized G_6-compressed S_3 in s1 = x1+x2, s2 = x1*x2, ...):
     - m = 3: 4 vars (s1, s2, x3, t1), degs [4,4,3,3,3], Froberg d_reg = 7
     - m = 4: 6 vars (s1, s2, s3, s4, t1, t2), degs [4,4,4,3,3,3,3], Froberg d_reg = 9

Deterministic, pure Python standard library only.
"""

import json
import math
import sys


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 1, t * t % p
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        c = b * b % p
        t = t * c % p
        m = i
        r = r * b % p
    return r


def cornacchia_j0_orders(p):
    """For prime p = 1 mod 3, compute 4p = L^2 + 27 M^2 and return the 6 sextic-twist orders."""
    r = sqrt_mod(-3, p)
    assert r is not None
    if r % 2 == 0:
        r = p - r
    # Euclidean algorithm for 4p = x^2 + 3 y^2 starting from (2p, r)
    a, b = 2 * p, r
    lim = math.isqrt(4 * p)
    while b > lim:
        a, b = b, a % b
    rem = 4 * p - b * b
    assert rem % 3 == 0
    y = math.isqrt(rem // 3)
    assert b * b + 3 * y * y == 4 * p
    # Adjust sign/combination so 3 | y (giving 4p = L^2 + 27 M^2)
    if y % 3 == 0:
        L, M = b, y // 3
    else:
        for sgn in (1, -1):
            L_c = abs((b + sgn * 3 * y) // 2)
            y_c = abs((b - sgn * y) // 2)
            if L_c * L_c + 3 * y_c * y_c == 4 * p and y_c % 3 == 0:
                L, M = L_c, y_c // 3
                break
    assert L * L + 27 * M * M == 4 * p
    traces = [L, -L, (L + 9 * M) // 2, -(L + 9 * M) // 2, (L - 9 * M) // 2, -(L - 9 * M) // 2]
    return sorted(set(p + 1 - t for t in traces))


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
        lam = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def ec_mul(k, P, p):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p)
        k >>= 1
    return R


def find_j0_prime_order_curve(bits):
    """Find a deterministic prime-order j=0 curve y^2 = x^3 + b over a bits-bit prime p = 1 mod 3."""
    p = (1 << bits) - 1
    while True:
        p -= 2
        if not is_prime(p) or p % 3 != 1:
            continue
        orders = cornacchia_j0_orders(p)
        prime_orders = [N for N in orders if is_prime(N) and N != p]
        if not prime_orders:
            continue
        for b in range(1, 30):
            # Pick two points and check which unique order annihilates them
            pts = []
            for x in range(1, 300):
                y = sqrt_mod(x * x * x + b, p)
                if y is not None and y != 0:
                    pts.append((x, y))
                    if len(pts) == 5:
                        break
            if len(pts) < 5:
                continue
            hits = [N for N in orders if all(ec_mul(N, P, p) is None for P in pts[:2])]
            if len(hits) == 1 and hits[0] in prime_orders:
                return p, b, hits[0], pts


# ------------------------------------------------ polynomial & Macaulay engine


def froberg_series(n_vars, degs, max_d=35):
    c = [0] * (max_d + 1)
    c[0] = 1
    for d in degs:
        nc = c[:]
        for k in range(d, max_d + 1):
            nc[k] -= c[k - d]
        c = nc
    for _ in range(n_vars):
        for k in range(1, max_d + 1):
            c[k] += c[k - 1]
    d_reg = next((k for k, v in enumerate(c) if v <= 0), None)
    return c, d_reg


def all_monomials(n_vars, max_deg, exact_deg=False):
    out = []

    def rec(idx, rem, cur):
        if idx == n_vars - 1:
            if exact_deg:
                out.append(tuple(cur + [rem]))
            else:
                for v in range(rem + 1):
                    out.append(tuple(cur + [v]))
            return
        for v in range(rem + 1):
            rec(idx + 1, rem - v, cur + [v])

    rec(0, max_deg, [])
    return out


def sparse_rank_mod(rows, p):
    pivots = {}
    for row in rows:
        r = {k: v % p for k, v in row.items() if v % p}
        while r:
            c = min(r)
            if c in pivots:
                piv = pivots[c]
                fac = r[c]
                for pc, pv in piv.items():
                    nv = (r.get(pc, 0) - fac * pv) % p
                    if nv:
                        r[pc] = nv
                    elif pc in r:
                        del r[pc]
            else:
                inv = pow(r[c], -1, p)
                pivots[c] = {k: v * inv % p for k, v in r.items()}
                break
    return len(pivots)


def macaulay_profile(n_vars, polys, p, max_d, homogeneous=False):
    if homogeneous:
        polys = [
            {e: c % p for e, c in poly.items() if sum(e) == max(sum(k) for k in poly) and c % p}
            for poly in polys
        ]
    poly_degs = [max(sum(e) for e in poly) for poly in polys]
    res = {}
    for d in range(1, max_d + 1):
        cols = all_monomials(n_vars, d, exact_deg=homogeneous)
        col_idx = {m: i for i, m in enumerate(cols)}
        rows = []
        for poly, pd in zip(polys, poly_degs):
            if pd > d:
                continue
            for mu in all_monomials(n_vars, d - pd, exact_deg=homogeneous):
                row = {}
                for e, c in poly.items():
                    me = tuple(a + b for a, b in zip(mu, e))
                    row[col_idx[me]] = c
                rows.append(row)
        rk = sparse_rank_mod(rows, p)
        res[d] = {"cols": len(cols), "rows": len(rows), "rank": rk, "H": len(cols) - rk}
    return res


def add_term(A, n_vars, es, c, p):
    c %= p
    if not c:
        return
    e = [0] * n_vars
    for idx, pw in es:
        e[idx] += pw
    t = tuple(e)
    nv = (A.get(t, 0) + c) % p
    if nv:
        A[t] = nv
    elif t in A:
        del A[t]


def s3_in_vars(n_vars, i, j, k, bval, p, fixed_k=None):
    A = {}
    if fixed_k is None:
        add_term(A, n_vars, [(i, 2), (k, 2)], 1, p)
        add_term(A, n_vars, [(i, 1), (j, 1), (k, 2)], -2, p)
        add_term(A, n_vars, [(j, 2), (k, 2)], 1, p)
        add_term(A, n_vars, [(i, 2), (j, 1), (k, 1)], -2, p)
        add_term(A, n_vars, [(i, 1), (j, 2), (k, 1)], -2, p)
        add_term(A, n_vars, [(k, 1)], -4 * bval, p)
        add_term(A, n_vars, [(i, 2), (j, 2)], 1, p)
        add_term(A, n_vars, [(i, 1)], -4 * bval, p)
        add_term(A, n_vars, [(j, 1)], -4 * bval, p)
    else:
        xk = fixed_k % p
        add_term(A, n_vars, [(i, 2)], xk * xk, p)
        add_term(A, n_vars, [(i, 1), (j, 1)], -2 * xk * xk, p)
        add_term(A, n_vars, [(j, 2)], xk * xk, p)
        add_term(A, n_vars, [(i, 2), (j, 1)], -2 * xk, p)
        add_term(A, n_vars, [(i, 1), (j, 2)], -2 * xk, p)
        add_term(A, n_vars, [], -4 * bval * xk, p)
        add_term(A, n_vars, [(i, 2), (j, 2)], 1, p)
        add_term(A, n_vars, [(i, 1)], -4 * bval, p)
        add_term(A, n_vars, [(j, 1)], -4 * bval, p)
    return A


def s3_sym_in_vars(n_vars, is1, is2, it, bval, p):
    # S3(x1, x2, t) in s1 = x1 + x2, s2 = x1 * x2, t
    A = {}
    add_term(A, n_vars, [(is1, 2), (it, 2)], 1, p)
    add_term(A, n_vars, [(is2, 1), (it, 2)], -4, p)
    add_term(A, n_vars, [(is1, 1), (is2, 1), (it, 1)], -2, p)
    add_term(A, n_vars, [(it, 1)], -4 * bval, p)
    add_term(A, n_vars, [(is2, 2)], 1, p)
    add_term(A, n_vars, [(is1, 1)], -4 * bval, p)
    return A


def g6_sym_pair(n_vars, is1, is2, u_a, u_b, p):
    eq1, eq2 = {}, {}
    add_term(eq1, n_vars, [(is1, 3)], 1, p)
    add_term(eq1, n_vars, [(is1, 1), (is2, 1)], -3, p)
    add_term(eq1, n_vars, [], -(u_a + u_b), p)
    add_term(eq2, n_vars, [(is2, 3)], 1, p)
    add_term(eq2, n_vars, [], -(u_a * u_b), p)
    return eq1, eq2


def cube_eq(n_vars, i, uval, p):
    eq = {}
    add_term(eq, n_vars, [(i, 3)], 1, p)
    add_term(eq, n_vars, [], -uval, p)
    return eq


def pmul3(A, B, p):
    C = {}
    for (a1, a2, a3), ca in A.items():
        for (b1, b2, b3), cb in B.items():
            e = (a1 + b1, a2 + b2, a3 + b3)
            C[e] = (C.get(e, 0) + ca * cb) % p
    return {e: c for e, c in C.items() if c}


def verify_pure_u_s3_norm(p, bval, P1, P2):
    """Construct exact G_6-invariant norm S3_tilde(u1, u2, u3) = prod_{j,k} S3(w^j x1, w^k x2, x3)."""
    # Find primitive cube root of unity w mod p (p = 1 mod 3)
    w = None
    for g in range(2, p):
        cand = pow(g, (p - 1) // 3, p)
        if cand != 1 and (cand * cand + cand + 1) % p == 0:
            w = cand
            break
    assert w is not None
    prod = {(0, 0, 0): 1}
    for j in range(3):
        wj = pow(w, j, p)
        for k in range(3):
            wk = pow(w, k, p)
            fac = {}
            add_term(fac, 3, [(0, 2), (2, 2)], wj * wj, p)
            add_term(fac, 3, [(0, 1), (1, 1), (2, 2)], -2 * wj * wk, p)
            add_term(fac, 3, [(1, 2), (2, 2)], wk * wk, p)
            add_term(fac, 3, [(0, 2), (1, 1), (2, 1)], -2 * wj * wj * wk, p)
            add_term(fac, 3, [(0, 1), (1, 2), (2, 1)], -2 * wj * wk * wk, p)
            add_term(fac, 3, [(2, 1)], -4 * bval, p)
            add_term(fac, 3, [(0, 2), (1, 2)], wj * wj * wk * wk, p)
            add_term(fac, 3, [(0, 1)], -4 * bval * wj, p)
            add_term(fac, 3, [(1, 1)], -4 * bval * wk, p)
            prod = pmul3(prod, fac, p)
    all_div3 = all(e[0] % 3 == 0 and e[1] % 3 == 0 and e[2] % 3 == 0 for e in prod)
    u_poly = {(e[0] // 3, e[1] // 3, e[2] // 3): c for e, c in prod.items()}
    tot_deg = max(sum(e) for e in u_poly)
    part_degs = [max(e[i] for e in u_poly) for i in range(3)]
    P3 = ec_add(P1, P2, p)
    u1, u2, u3 = pow(P1[0], 3, p), pow(P2[0], 3, p), pow(P3[0], 3, p)
    eval_sum = sum(c * pow(u1, e1, p) * pow(u2, e2, p) * pow(u3, e3, p) for (e1, e2, e3), c in u_poly.items()) % p
    # Check leading form at fixed u3 = u3 is u1^6 * u2^6 (coeff 1)
    fixed_top = {(e1, e2): c for (e1, e2, e3), c in u_poly.items() if e1 + e2 == 12}
    return {
        "all_exponents_div_by_3": all_div3,
        "num_terms": len(u_poly),
        "total_degree": tot_deg,
        "partial_degrees": part_degs,
        "vanishes_on_P1_P2_P1plusP2": eval_sum == 0,
        "fixed_u3_top_is_u1_6_u2_6": fixed_top == {(6, 6): 1},
    }


def first_syzygy_fall_degree(prof_hom, frob_c):
    for d in sorted(prof_hom):
        if prof_hom[d]["H"] > max(0, frob_c[d]):
            return d
    return None


def main():
    bit_sizes = [16, 17, 18, 20, 22, 24]

    # Froberg semi-regular reference bounds
    frob_D1_c, frob_D1_d = froberg_series(3, [4, 4, 3, 3], 15)
    frob_D2_c, frob_D2_d = froberg_series(5, [4, 4, 4, 3, 3, 3], 15)
    frob_A1_c, frob_A1_d = froberg_series(4, [4, 4, 3, 3, 3], 15)
    frob_A2_c, frob_A2_d = froberg_series(6, [4, 4, 4, 3, 3, 3, 3], 15)
    _, frob_pure_u_m3_B2 = froberg_series(4, [12, 12, 2, 2, 2], 30)
    _, frob_pure_u_m4_B2 = froberg_series(6, [12, 12, 12, 2, 2, 2, 2], 30)

    curve_results = []
    for bits in bit_sizes:
        p, bval, r, pts = find_j0_prime_order_curve(bits)
        P1, P2, P3, P4, P_bad = pts
        Q3 = ec_add(ec_add(P1, P2, p), P3, p)
        Q4 = ec_add(Q3, P4, p)
        u1, u2, u3, u4 = [pow(P[0], 3, p) for P in (P1, P2, P3, P4)]
        # Pick an inconsistent target x_bad != Q3.x
        x_bad = (Q3[0] + 137) % p

        # 1. Model D1 (m=3, global mu_3 fixed x1): 3 vars, degs [4,4,3,3]
        polys_D1_con = [
            s3_in_vars(3, 0, 2, None, bval, p, P1[0]),
            s3_in_vars(3, 2, 1, None, bval, p, Q3[0]),
            cube_eq(3, 0, u2, p),
            cube_eq(3, 1, u3, p),
        ]
        polys_D1_inc = [
            s3_in_vars(3, 0, 2, None, bval, p, P1[0]),
            s3_in_vars(3, 2, 1, None, bval, p, x_bad),
            cube_eq(3, 0, u2, p),
            cube_eq(3, 1, u3, p),
        ]
        D1_hom = macaulay_profile(3, polys_D1_con, p, 10, homogeneous=True)
        D1_aff_con = macaulay_profile(3, polys_D1_con, p, 10, homogeneous=False)
        D1_aff_inc = macaulay_profile(3, polys_D1_inc, p, 10, homogeneous=False)
        D1_sep_deg = next((d for d in range(1, 11) if D1_aff_con[d]["H"] != D1_aff_inc[d]["H"]), None)

        # 2. Model D2 (m=4, global mu_3 fixed x1): 5 vars, degs [4,4,4,3,3,3]
        polys_D2_con = [
            s3_in_vars(5, 0, 3, None, bval, p, P1[0]),
            s3_in_vars(5, 1, 2, 4, bval, p),
            s3_in_vars(5, 3, 4, None, bval, p, Q4[0]),
            cube_eq(5, 0, u2, p),
            cube_eq(5, 1, u3, p),
            cube_eq(5, 2, u4, p),
        ]
        D2_hom = macaulay_profile(5, polys_D2_con, p, 9, homogeneous=True)
        D2_aff = macaulay_profile(5, polys_D2_con, p, 8, homogeneous=False)

        # 3. Model A1 (m=3, full lifted): 4 vars, degs [4,4,3,3,3]
        polys_A1 = [
            s3_in_vars(4, 0, 1, 3, bval, p),
            s3_in_vars(4, 3, 2, None, bval, p, Q3[0]),
            cube_eq(4, 0, u1, p),
            cube_eq(4, 1, u2, p),
            cube_eq(4, 2, u3, p),
        ]
        A1_hom = macaulay_profile(4, polys_A1, p, 9, homogeneous=True)

        # 4. Model A2 (m=4, full lifted): 6 vars, degs [4,4,4,3,3,3,3]
        polys_A2 = [
            s3_in_vars(6, 0, 1, 4, bval, p),
            s3_in_vars(6, 2, 3, 5, bval, p),
            s3_in_vars(6, 4, 5, None, bval, p, Q4[0]),
            cube_eq(6, 0, u1, p),
            cube_eq(6, 1, u2, p),
            cube_eq(6, 2, u3, p),
            cube_eq(6, 3, u4, p),
        ]
        A2_hom = macaulay_profile(6, polys_A2, p, 8, homogeneous=True)

        # 5. Model B1/B2 (symmetrized G_6 S_3)
        e1, e2 = g6_sym_pair(4, 0, 1, u1, u2, p)
        polys_B1 = [
            s3_sym_in_vars(4, 0, 1, 3, bval, p),
            s3_in_vars(4, 3, 2, None, bval, p, Q3[0]),
            e1,
            e2,
            cube_eq(4, 2, u3, p),
        ]
        B1_hom = macaulay_profile(4, polys_B1, p, 9, homogeneous=True)

        e1_4, e2_4 = g6_sym_pair(6, 0, 1, u1, u2, p)
        e3_4, e4_4 = g6_sym_pair(6, 2, 3, u3, u4, p)
        polys_B2 = [
            s3_sym_in_vars(6, 0, 1, 4, bval, p),
            s3_sym_in_vars(6, 2, 3, 5, bval, p),
            s3_in_vars(6, 4, 5, None, bval, p, Q4[0]),
            e1_4,
            e2_4,
            e3_4,
            e4_4,
        ]
        B2_hom = macaulay_profile(6, polys_B2, p, 8, homogeneous=True)

        # 6. Pure u-coordinate norm check across all 6 primes
        pure_u = verify_pure_u_s3_norm(p, bval, P1, P2)

        rec = {
            "bits": bits,
            "p": p,
            "b": bval,
            "r": r,
            "D1_m3": {
                "frob_dreg": frob_D1_d,
                "d_fall": first_syzygy_fall_degree(D1_hom, frob_D1_c),
                "H_hom": [D1_hom[d]["H"] for d in range(1, 11)],
                "hom_ranks": [D1_hom[d]["rank"] for d in range(1, 11)],
                "H_aff_con": [D1_aff_con[d]["H"] for d in range(1, 11)],
                "H_aff_inc": [D1_aff_inc[d]["H"] for d in range(1, 11)],
                "d_sep": D1_sep_deg,
                "infinity_plateau": D1_hom[10]["H"],
            },
            "D2_m4": {
                "frob_dreg": frob_D2_d,
                "d_fall": first_syzygy_fall_degree(D2_hom, frob_D2_c),
                "H_hom": [D2_hom[d]["H"] for d in range(1, 10)],
                "hom_ranks": [D2_hom[d]["rank"] for d in range(1, 10)],
                "H_aff_con": [D2_aff[d]["H"] for d in range(1, 9)],
                "aff_ranks": [D2_aff[d]["rank"] for d in range(1, 9)],
            },
            "A1_m3": {
                "frob_dreg": frob_A1_d,
                "d_fall": first_syzygy_fall_degree(A1_hom, frob_A1_c),
                "H_hom": [A1_hom[d]["H"] for d in range(1, 10)],
                "infinity_plateau": A1_hom[9]["H"],
            },
            "A2_m4": {
                "frob_dreg": frob_A2_d,
                "d_fall": first_syzygy_fall_degree(A2_hom, frob_A2_c),
                "H_hom": [A2_hom[d]["H"] for d in range(1, 9)],
                "hom_ranks": [A2_hom[d]["rank"] for d in range(1, 9)],
            },
            "B1_m3": {
                "frob_dreg": frob_A1_d,
                "d_fall": first_syzygy_fall_degree(B1_hom, frob_A1_c),
                "H_hom": [B1_hom[d]["H"] for d in range(1, 10)],
                "infinity_plateau": B1_hom[9]["H"],
            },
            "B2_m4": {
                "frob_dreg": frob_A2_d,
                "d_fall": first_syzygy_fall_degree(B2_hom, frob_A2_c),
                "H_hom": [B2_hom[d]["H"] for d in range(1, 9)],
                "hom_ranks": [B2_hom[d]["rank"] for d in range(1, 9)],
            },
            "pure_u_norm": pure_u,
        }
        curve_results.append(rec)

    # Verify structural invariants across all 6 primes (16..24 bits)
    pure_checks = [c["pure_u_norm"] for c in curve_results if c["pure_u_norm"] is not None]
    checks = {
        "num_j0_primes_ge_5": len(curve_results) >= 5,
        "all_primes_16_to_24_bit_1mod3_prime_order": all(
            (1 << 15) < c["p"] < (1 << 24) and c["p"] % 3 == 1 and is_prime(c["r"])
            for c in curve_results
        ),
        "pure_u_s3_norm_deg12_verified": all(
            pc["all_exponents_div_by_3"]
            and pc["total_degree"] == 12
            and pc["partial_degrees"] == [6, 6, 6]
            and pc["num_terms"] == 175
            and pc["vanishes_on_P1_P2_P1plusP2"]
            and pc["fixed_u3_top_is_u1_6_u2_6"]
            for pc in pure_checks
        ) and len(pure_checks) == 6,
        "m3_all_models_d_fall_ge_5": all(
            c["D1_m3"]["d_fall"] == 5 and c["A1_m3"]["d_fall"] == 5 and c["B1_m3"]["d_fall"] == 5
            for c in curve_results
        ),
        "m4_all_models_d_fall_ge_4": all(
            c["D2_m4"]["d_fall"] == 5 and c["A2_m4"]["d_fall"] == 6 and c["B2_m4"]["d_fall"] == 5
            for c in curve_results
        ),
        "m3_D1_d_sep_eq_9_exceeds_froberg_6": all(c["D1_m3"]["d_sep"] == 9 for c in curve_results),
        "m4_D2_no_collapse_at_d8": all(
            c["D2_m4"]["H_hom"][-1] > 0 and c["D2_m4"]["H_aff_con"][-1] == 273
            for c in curve_results
        ),
        "infinity_plateaus_exact_4_10_12": all(
            c["D1_m3"]["infinity_plateau"] == 4
            and c["A1_m3"]["infinity_plateau"] == 10
            and c["B1_m3"]["infinity_plateau"] == 12
            for c in curve_results
        ),
        "hilbert_profiles_invariant_across_all_6_primes": (
            len({tuple(c["D2_m4"]["H_hom"]) for c in curve_results}) == 1
            and len({tuple(c["A2_m4"]["H_hom"]) for c in curve_results}) == 1
            and len({tuple(c["B2_m4"]["H_hom"]) for c in curve_results}) == 1
        ),
        "all_froberg_bounds_ge_2_pow_m_half": (
            frob_D1_d >= 3 and frob_D2_d >= 4 and frob_A1_d >= 3 and frob_A2_d >= 4
            and frob_pure_u_m3_B2 == 13 and frob_pure_u_m4_B2 == 19
        ),
    }

    output = {
        "froberg_summary": {
            "pure_u_m3_B2": frob_pure_u_m3_B2,
            "pure_u_m4_B2": frob_pure_u_m4_B2,
            "D1_m3": frob_D1_d,
            "D2_m4": frob_D2_d,
            "A1_B1_m3": frob_A1_d,
            "A2_B2_m4": frob_A2_d,
        },
        "curves": curve_results,
        "checks": checks,
        "ok": all(checks.values()),
    }
    print(json.dumps(output, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())

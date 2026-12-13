#!/usr/bin/env python3
"""
T-0104: Exact Eisenstein Ideal Rigidity, Voronoi/MITM Lower Bound, and
G_6-Invariant Riemann-Roch Barrier on Pseudo-Mersenne j = 0 CM Curves
E/F_p : y^2 = x^3 + b (p = 2^k - c = 1 mod 3, #E(F_p) = r prime, h = 1).

Exhaustively verifies:
1. Theorem 1 (Eisenstein Ideal Rigidity):
   Across pseudo-Mersenne prime-order j=0 curves from 7-bit up to 256-bit secp256k1:
   - Exact Eisenstein generator rho = a + b*omega of L_GLV = {(u,v): u + lam*v = 0 mod r}
     satisfies N(rho) = a^2 - a*b + b^2 == r and (a + b*lam) % r == 0.
   - Exact 3-rotation Euclidean norm identity:
     ||rho||_2^2 + ||omega*rho||_2^2 + ||omega^2*rho||_2^2 == 4*r.
   - Unconditional two-sided shortest-vector bound: 2*r <= 3*lambda_1(L_GLV)^2 <= 4*r.
   - Exhaustive Voronoi covering verification over ALL n in Z/rZ on small pseudo-Mersenne
     j=0 curves: every n has a representative alpha = u + v*omega with N(alpha) <= floor(r/3).
2. Theorem 2 (G_6-Invariant Riemann-Roch Relation-Harvesting Barrier):
   Exhaustive enumeration of all p lines in P(L(3O - (Q))) across all Q in E(F_p)\\{O}
   for G_6-invariant factor bases F = mu_6 * U (|F| = 6*B_orb), verifying:
   - 0 mismatches between smooth line count and |M_2(F, -Q)|,
   - Exact G_6-orbit invariance smooth(sigma(Q)) == smooth(Q) for all sigma in G_6,
   - Exact Fraction match for target-averaged smoothness E_Q[p_smooth].
"""

import json
import math
import time
from collections import Counter
from fractions import Fraction


def is_probable_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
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


def tonelli_shanks(n: int, p: int):
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1
        t2 = (t * t) % p
        while t2 != 1:
            t2 = (t2 * t2) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def cube_root_unity(p: int) -> int:
    assert (p - 1) % 3 == 0
    for g in range(2, p):
        b = pow(g, (p - 1) // 3, p)
        if b != 1 and (b * b + b + 1) % p == 0:
            return b
    raise RuntimeError("No cube root of unity")


def ec_add(P, Q, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, P, p: int):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, p)
        A = ec_add(A, A, p)
        k >>= 1
    return R


def cornacchia_3(p: int):
    """Solve 4*p = t^2 + 3*y^2 for prime p = 1 mod 3."""
    s = tonelli_shanks(-3, p)
    assert s is not None
    if s % 2 == 0:
        s = p - s
    # Extended Euclidean algorithm starting from (2*p, s) until r <= 2*sqrt(p)
    r0, r1 = 2 * p, s
    limit = math.isqrt(4 * p)
    while r1 > limit:
        r0, r1 = r1, r0 % r1
    rem = 4 * p - r1 * r1
    assert rem % 3 == 0
    y2 = rem // 3
    y = math.isqrt(y2)
    assert y * y == y2
    return r1, y


def find_pseudo_mersenne_j0_curve(k: int):
    """
    Find a prime-order j=0 curve E/F_p : y^2 = x^3 + b with pseudo-Mersenne p = 2^k - c = 1 (mod 3),
    #E(F_p) = r prime (h = 1), returning (p, c, b, r, beta, lam, P).
    """
    base = 1 << k
    for c in range(1, min(2000, base - 7)):
        p = base - c
        if p % 3 != 1 or not is_probable_prime(p):
            continue
        t0, y0 = cornacchia_3(p)
        # Possible traces of Frobenius on j=0 curves: +-t0, +-(t0+3*y0)/2, +-(t0-3*y0)/2
        cand_traces = [t0, -t0]
        if (t0 + 3 * y0) % 2 == 0:
            cand_traces.extend([(t0 + 3 * y0) // 2, -(t0 + 3 * y0) // 2])
        if (t0 - 3 * y0) % 2 == 0:
            cand_traces.extend([(t0 - 3 * y0) // 2, -(t0 - 3 * y0) // 2])
        prime_orders = [p + 1 - tr for tr in dict.fromkeys(cand_traces) if is_probable_prime(p + 1 - tr)]
        if not prime_orders:
            continue
        beta = cube_root_unity(p)
        for b in range(1, 25):
            # Find a point P on y^2 = x^3 + b
            P = None
            for x in range(1, 100):
                y = tonelli_shanks((pow(x, 3, p) + b) % p, p)
                if y is not None and y != 0:
                    P = (x, y)
                    break
            if P is None:
                continue
            for r in prime_orders:
                if ec_mul(r, P, p) is None:
                    # Find exact lambda with phi(P) = (beta*x, y) == [lam]P
                    phiP = ((beta * P[0]) % p, P[1])
                    lam_cand = cube_root_unity(r)
                    lam2 = (-1 - lam_cand) % r
                    if ec_mul(lam_cand, P, p) == phiP:
                        lam = lam_cand
                    elif ec_mul(lam2, P, p) == phiP:
                        lam = lam2
                    else:
                        continue
                    return p, c, b, r, beta, lam, P
    raise RuntimeError(f"No pseudo-Mersenne j=0 prime-order curve found for k={k}")


def eisenstein_norm(a: int, b: int) -> int:
    """N(a + b*omega) = a^2 - a*b + b^2."""
    return a * a - a * b + b * b


def find_eisenstein_generator(r: int, lam: int):
    """
    Find exact Eisenstein prime rho = a + b*omega generating L_GLV = {(u,v): u + lam*v = 0 mod r},
    satisfying N(rho) = a^2 - a*b + b^2 == r and (a + b*lam) % r == 0.
    """
    # Exact Gauss lattice reduction on L_GLV using the Eisenstein inner product
    # < (u1,v1), (u2,v2) >_E = 2*u1*u2 - u1*v2 - v1*u2 + 2*v1*v2 (twice the real part of alpha1 * conj(alpha2))
    # Start with basis of L_GLV: v1 = (r, 0), v2 = (-lam, 1) -> u + lam*v = 0 mod r!
    v1 = (r, 0)
    v2 = (-lam, 1)

    def en(v):
        return v[0] * v[0] - v[0] * v[1] + v[1] * v[1]

    def edot2(v, w):
        return 2 * v[0] * w[0] - v[0] * w[1] - v[1] * w[0] + 2 * v[1] * w[1]

    while True:
        if en(v2) < en(v1):
            v1, v2 = v2, v1
        n1 = en(v1)
        # Nearest integer q to <v1, v2>_E / (2 * N(v1))
        num = edot2(v1, v2)
        den = 2 * n1
        q = (num + n1) // den if num >= 0 else -((-num + n1) // den)
        if q == 0:
            break
        v2_new = (v2[0] - q * v1[0], v2[1] - q * v1[1])
        if en(v2_new) >= en(v2):
            break
        v2 = v2_new

    a, b = v1
    assert en(v1) == r, f"Expected N(rho)=r, got {en(v1)} vs {r}"
    assert (a + b * lam) % r == 0
    return a, b


def verify_glv_euclidean_shortest(r: int, lam: int, a: int, b: int):
    """
    Verify:
    1) ||rho||_2^2 + ||omega*rho||_2^2 + ||omega^2*rho||_2^2 == 4*r
    2) Exact Euclidean shortest vector lambda_1(L_GLV) via standard Euclidean Gauss reduction
       satisfies 2*r <= 3*lambda_1^2 <= 4*r and equals min_{k in {0,1,2}} ||omega^k * rho||_2^2.
    """
    r0 = (a, b)
    r1 = (-b, a - b)      # omega * (a + b*omega) = -b + (a-b)*omega
    r2 = (b - a, -a)      # omega^2 * (a + b*omega) = (b-a) - a*omega
    n0 = r0[0] ** 2 + r0[1] ** 2
    n1 = r1[0] ** 2 + r1[1] ** 2
    n2 = r2[0] ** 2 + r2[1] ** 2
    assert n0 + n1 + n2 == 4 * r

    # Independent Euclidean Gauss reduction on L_GLV
    v1 = (r, 0)
    v2 = (-lam, 1)
    while True:
        if v2[0] ** 2 + v2[1] ** 2 < v1[0] ** 2 + v1[1] ** 2:
            v1, v2 = v2, v1
        d1 = v1[0] ** 2 + v1[1] ** 2
        dot = v1[0] * v2[0] + v1[1] * v2[1]
        q = (2 * dot + d1) // (2 * d1) if dot >= 0 else -((-2 * dot + d1) // (2 * d1))
        if q == 0:
            break
        v2_new = (v2[0] - q * v1[0], v2[1] - q * v1[1])
        if v2_new[0] ** 2 + v2_new[1] ** 2 >= v2[0] ** 2 + v2[1] ** 2:
            break
        v2 = v2_new
    lam1_sq = v1[0] ** 2 + v1[1] ** 2
    assert 2 * r <= 3 * lam1_sq <= 4 * r
    assert lam1_sq == min(n0, n1, n2)
    return n0, n1, n2, lam1_sq


def verify_voronoi_exhaustive(r: int, lam: int, a: int, b: int):
    """
    Exhaustively check ALL n in Z/rZ: find minimum N(u + v*omega) among all
    u + v*lam == n (mod r) by rounding n / rho in Q(omega) and checking the
    3x3 neighborhood of the nearest Eisenstein integer. Verify max_n min N(alpha) <= floor(r/3).
    """
    # n / rho = n * conj(rho) / r; conj(a + b*omega) = (a - b) - b*omega
    # In basis (1, omega): n * conj(rho) = n*(a-b) + (-n*b)*omega
    max_min_norm = 0
    for n in range(r):
        # Exact rational coords (c0/r, c1/r) of n / rho in Z[omega]
        c0 = n * (a - b)
        c1 = -n * b
        q0 = (2 * c0 + r) // (2 * r) if c0 >= 0 else -((-2 * c0 + r) // (2 * r))
        q1 = (2 * c1 + r) // (2 * r) if c1 >= 0 else -((-2 * c1 + r) // (2 * r))
        best = r * 10
        for dq0 in (-1, 0, 1):
            for dq1 in (-1, 0, 1):
                # (q0 + dq0 + (q1 + dq1)*omega) * (a + b*omega)
                x0 = q0 + dq0
                x1 = q1 + dq1
                # prod = (x0*a - x1*b) + (x0*b + x1*a - x1*b)*omega
                u = n - (x0 * a - x1 * b)
                v = -(x0 * b + x1 * a - x1 * b)
                assert (u + v * lam) % r == n
                nm = eisenstein_norm(u, v)
                if nm < best:
                    best = nm
        if best > max_min_norm:
            max_min_norm = best
    assert max_min_norm <= r // 3
    return max_min_norm


def verify_g6_riemann_roch_d2(p: int, b: int, r: int, beta: int, B_orb: int):
    """
    Exhaustively verify Theorem 2 (G_6-invariant Riemann-Roch relation harvesting, m=3, k=0, d=2)
    for a G_6-invariant factor base F = mu_6 * U of B_orb unramified orbits (|F| = 6*B_orb)
    across ALL Q in E(F_p)\\{O}.
    """
    # Enumerate all affine points on y^2 = x^3 + b
    pts = []
    orbits = {}
    for x in range(p):
        y = tonelli_shanks((pow(x, 3, p) + b) % p, p)
        if y is not None:
            pts.append((x, y))
            if y != 0:
                pts.append((x, (-y) % p))
    assert len(pts) + 1 == r

    for pt in pts:
        u = pow(pt[0], 3, p)
        orbits.setdefault(u, []).append(pt)

    unram = [u for u, members in sorted(orbits.items()) if len(members) == 6]
    chosen_u = unram[:B_orb]
    F_list = []
    for u in chosen_u:
        F_list.extend(orbits[u])
    F_set = set(F_list)
    assert len(F_list) == 6 * B_orb

    # Count unordered 2-multisets in F_list by sum
    m2 = Counter()
    for i in range(len(F_list)):
        Pi = F_list[i]
        for j in range(i, len(F_list)):
            m2[ec_add(Pi, F_list[j], p)] += 1

    # Exhaustively enumerate all p lines through every Q in E(F_p)\{O}
    bijection_mismatches = 0
    orbit_invariance_mismatches = 0
    inv2 = (p + 1) // 2
    smooth_by_Q = {}
    total_smooth = 0
    for Q in pts:
        xQ, yQ = Q
        negQ = (xQ, (-yQ) % p)
        cnt = 0
        for lam in range(p):
            c1 = (xQ - lam * lam) % p
            c0 = (xQ * xQ - 2 * lam * yQ + lam * lam * xQ) % p
            disc = (c1 * c1 - 4 * c0) % p
            s = tonelli_shanks(disc, p)
            if s is None:
                continue
            r1 = ((-c1 + s) * inv2) % p
            r2 = ((-c1 - s) * inv2) % p
            y1 = (yQ + lam * (r1 - xQ)) % p
            y2 = (yQ + lam * (r2 - xQ)) % p
            if (r1, y1) in F_set and (r2, y2) in F_set:
                cnt += 1
        if cnt != m2[negQ]:
            bijection_mismatches += 1
        smooth_by_Q[Q] = cnt
        total_smooth += cnt

    # Check exact G_6-orbit invariance
    for u, members in orbits.items():
        vals = {smooth_by_Q[Q] for Q in members}
        if len(vals) != 1:
            orbit_invariance_mismatches += 1

    lhs_avg = Fraction(total_smooth, (r - 1) * p)
    rhs_avg = Fraction(math.comb(6 * B_orb + 1, 2) - m2[None], (r - 1) * p)
    avg_exact_match = (lhs_avg == rhs_avg)

    return {
        "p": p,
        "r": r,
        "B_orb": B_orb,
        "F_size": len(F_list),
        "targets_checked": len(pts),
        "bijection_mismatches": bijection_mismatches,
        "orbit_invariance_mismatches": orbit_invariance_mismatches,
        "avg_exact_match": avg_exact_match,
        "avg_p_smooth": float(lhs_avg),
    }


def main():
    t0 = time.perf_counter()

    # 1) Pseudo-Mersenne prime-order j=0 curves across bit sizes k in {7, 10, 14, 20, 28} + 256b secp256k1
    curves = []
    for k in [7, 10, 14, 20, 28]:
        p, c, b, r, beta, lam, P = find_pseudo_mersenne_j0_curve(k)
        curves.append((f"PM-{k}b", k, p, c, b, r, beta, lam))

    # Official 256-bit secp256k1 (p = 2^256 - 2^32 - 977, b = 7, h = 1)
    p256 = (1 << 256) - (1 << 32) - 977
    r256 = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
    beta256 = 0x7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE
    lam256 = 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72
    assert (beta256 * beta256 + beta256 + 1) % p256 == 0
    assert (lam256 * lam256 + lam256 + 1) % r256 == 0
    curves.append(("secp256k1", 256, p256, (1 << 32) + 977, 7, r256, beta256, lam256))

    rigidity_reports = []
    voronoi_checks = 0
    for name, k, p, c, b, r, beta, lam in curves:
        a_e, b_e = find_eisenstein_generator(r, lam)
        n0, n1, n2, lam1_sq = verify_glv_euclidean_shortest(r, lam, a_e, b_e)
        entry = {
            "name": name,
            "k": k,
            "c": c,
            "b": b,
            "r_bits": r.bit_length(),
            "N_rho_eq_r": (eisenstein_norm(a_e, b_e) == r),
            "sum_3rot_eq_4r": (n0 + n1 + n2 == 4 * r),
            "lam1_sq_over_r": round(lam1_sq / r, 6),
            "in_2_3_to_4_3": (2 * r <= 3 * lam1_sq <= 4 * r),
        }
        if k <= 10:
            max_vn = verify_voronoi_exhaustive(r, lam, a_e, b_e)
            entry["voronoi_max_norm"] = max_vn
            entry["voronoi_bound_floor_r_3"] = r // 3
            voronoi_checks += r
        rigidity_reports.append(entry)

    # 2) Exhaustive G_6-invariant Riemann-Roch verification on PM-7b
    _, _, p7, _, b7, r7, beta7, _ = curves[0]
    rr_res = verify_g6_riemann_roch_d2(p7, b7, r7, beta7, B_orb=3)

    elapsed = round(time.perf_counter() - t0, 3)
    all_rigidity_ok = all(
        e["N_rho_eq_r"] and e["sum_3rot_eq_4r"] and e["in_2_3_to_4_3"]
        for e in rigidity_reports
    )
    ok = (
        all_rigidity_ok
        and voronoi_checks > 0
        and rr_res["bijection_mismatches"] == 0
        and rr_res["orbit_invariance_mismatches"] == 0
        and rr_res["avg_exact_match"]
    )

    print("# Eisenstein Rigidity & Euclidean Shortest-Vector Verification:")
    for e in rigidity_reports:
        print("#  ", e)
    print("# G_6-Invariant Riemann-Roch Exhaustive Check (d=2):")
    print("#  ", rr_res)

    out = {
        "ok": ok,
        "curves_verified": len(rigidity_reports),
        "includes_secp256k1": True,
        "all_N_rho_eq_r": all(e["N_rho_eq_r"] for e in rigidity_reports),
        "all_sum_3rot_eq_4r": all(e["sum_3rot_eq_4r"] for e in rigidity_reports),
        "all_lam1_in_2_3_to_4_3": all(e["in_2_3_to_4_3"] for e in rigidity_reports),
        "voronoi_scalars_checked": voronoi_checks,
        "rr_targets_checked": rr_res["targets_checked"],
        "rr_bijection_mismatches": rr_res["bijection_mismatches"],
        "rr_orbit_invariance_mismatches": rr_res["orbit_invariance_mismatches"],
        "rr_avg_exact_match": rr_res["avg_exact_match"],
        "elapsed_s": elapsed,
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()

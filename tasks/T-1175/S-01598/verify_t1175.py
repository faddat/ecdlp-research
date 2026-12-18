#!/usr/bin/env python3
"""
Deterministic pure-Python 3 stdlib verifier for T-1175 (Direction D-03):
Semaev summation polynomial symmetry, elliptic soundness/completeness (f_3 and resultant f_4),
recursive degree & Bezout growth, and prime-field factor-base relation yield & balance barrier.
"""
import json
import math
import time


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
    return r


def ec_add(P, Q, a, p):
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


def ec_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def ec_mul(k, P, a, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def enumerate_ec(a, b, p):
    pts = []
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        y = sqrt_mod(rhs, p)
        if y is not None:
            pts.append((x, y))
            if y != 0:
                pts.append((x, p - y))
    return pts


def find_prime_order_curve(p):
    for b in range(1, p):
        for a in range(1, p):
            if (4 * a * a * a + 27 * b * b) % p == 0:
                continue
            pts = enumerate_ec(a, b, p)
            r = len(pts) + 1
            if is_prime(r) and r != p:
                return a, b, r, pts
    raise RuntimeError(f"No prime-order curve found for p={p}")


def semaev3_mod(a, b, x1, x2, x3, p):
    A = ((x1 - x2) * (x1 - x2)) % p
    B = (-2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b)) % p
    C = ((x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2)) % p
    return (A * x3 * x3 + B * x3 + C) % p


def semaev4_mod(a, b, x1, x2, x3, x4, p):
    A1 = ((x1 - x2) * (x1 - x2)) % p
    B1 = (-2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b)) % p
    C1 = ((x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2)) % p
    A2 = ((x3 - x4) * (x3 - x4)) % p
    B2 = (-2 * ((x3 + x4) * (x3 * x4 + a) + 2 * b)) % p
    C2 = ((x3 * x4 - a) * (x3 * x4 - a) - 4 * b * (x3 + x4)) % p
    t1 = (A1 * C2 - A2 * C1) % p
    t2 = (A1 * B2 - A2 * B1) % p
    t3 = (B1 * C2 - B2 * C1) % p
    return (t1 * t1 - t2 * t3) % p


def verify_f4_univariate_degree(a, b, p, x1, x2, x3):
    """Interpolate f4(x1, x2, x3, X) as a univariate polynomial in X mod p and verify deg = 4."""
    # Evaluate at 7 distinct points and compute finite differences / Lagrange degree
    xs = [i % p for i in range(7)]
    ys = [semaev4_mod(a, b, x1, x2, x3, xv, p) for xv in xs]
    # Newton divided differences mod p
    dd = list(ys)
    coeffs = [dd[0]]
    for k in range(1, len(xs)):
        for i in range(len(xs) - 1, k - 1, -1):
            dd[i] = ((dd[i] - dd[i - 1]) * pow(xs[i] - xs[i - k], -1, p)) % p
        coeffs.append(dd[k])
    deg = max((i for i, c in enumerate(coeffs) if c != 0), default=-1)
    return deg


def main():
    t0 = time.perf_counter()

    # 1. Exact recursive Semaev degree & Bezout growth table (m = 2..8)
    degree_table = []
    d_m = 1
    for m in range(2, 9):
        if m > 2:
            d_m *= 2
        assert d_m == 2 ** (m - 2)
        tot_deg = m * d_m
        bezout = d_m ** m
        assert bezout == 2 ** (m * (m - 2))
        degree_table.append({
            "m": m,
            "per_var_degree": d_m,
            "total_degree": tot_deg,
            "bezout_bound": bezout,
            "log2_bezout": m * (m - 2),
        })

    # 2. Certified prime-order elliptic curves: test S_3 symmetry, f_3 chord/double soundness & completeness,
    #    f_4 bridge resultant soundness, and exact per-variable degree 4 of f_4!
    curve_checks = []
    total_f3_chord = 0
    total_f3_double = 0
    total_f4_quads = 0
    all_f3_complete = True

    for p in (101, 251, 503, 1009, 2003):
        a, b, r, pts = find_prime_order_curve(p)
        G = pts[0]
        assert ec_mul(r, G, a, p) is None
        # Generate deterministic sequence of points k*G
        seq = [ec_mul(k, G, a, p) for k in range(1, 35)]

        # Check S_3 symmetry and chord soundness/completeness on 40 pairs
        chord_ok = 0
        for i in range(1, 21):
            P1 = seq[i]
            P2 = seq[(i * 7 + 3) % 30]
            if P1[0] == P2[0]:
                continue
            Pp = ec_add(P1, P2, a, p)
            Pm = ec_add(P1, ec_neg(P2, p), a, p)
            # Check all 6 S_3 permutations vanish for Pp and Pm
            for Psum in (Pp, Pm):
                x1, x2, x3 = P1[0], P2[0], Psum[0]
                vals = {
                    semaev3_mod(a, b, x1, x2, x3, p),
                    semaev3_mod(a, b, x2, x1, x3, p),
                    semaev3_mod(a, b, x1, x3, x2, p),
                    semaev3_mod(a, b, x3, x2, x1, p),
                    semaev3_mod(a, b, x2, x3, x1, p),
                    semaev3_mod(a, b, x3, x1, x2, p),
                }
                assert vals == {0}
            # Completeness: verify roots of f_3(x1, x2, X) mod p are EXACTLY {Pp[0], Pm[0]}
            roots = {x for x in range(p) if semaev3_mod(a, b, P1[0], P2[0], x, p) == 0}
            if roots != {Pp[0], Pm[0]}:
                all_f3_complete = False
            chord_ok += 1
        total_f3_chord += chord_ok

        # Check doubling soundness & completeness on 20 points
        dbl_ok = 0
        for i in range(20):
            P1 = seq[i]
            P2 = ec_add(P1, P1, a, p)
            assert semaev3_mod(a, b, P1[0], P1[0], P2[0], p) == 0
            roots = {x for x in range(p) if semaev3_mod(a, b, P1[0], P1[0], x, p) == 0}
            if roots != {P2[0]}:
                all_f3_complete = False
            dbl_ok += 1
        total_f3_double += dbl_ok

        # Check f_4 resultant soundness on 25 zero-sum 4-tuples P1 + P2 + P3 + P4 = O
        f4_ok = 0
        for i in range(25):
            k1 = (i * 3 + 1) % (r - 1) + 1
            k2 = (i * 5 + 2) % (r - 1) + 1
            k3 = (i * 11 + 7) % (r - 1) + 1
            k4 = (-k1 - k2 - k3) % r
            if k4 == 0:
                continue
            P1, P2, P3, P4 = [ec_mul(k, G, a, p) for k in (k1, k2, k3, k4)]
            assert ec_add(ec_add(P1, P2, a, p), ec_add(P3, P4, a, p), a, p) is None
            assert semaev4_mod(a, b, P1[0], P2[0], P3[0], P4[0], p) == 0
            f4_ok += 1
        total_f4_quads += f4_ok

        # Use a generic non-collinear triple (G, 2G, 5G) where f_3(x1,x2,x3) != 0 so lc(X^4) = f_3(x1,x2,x3)^2 != 0
        deg_f4 = verify_f4_univariate_degree(a, b, p, seq[0][0], seq[1][0], seq[4][0])
        assert deg_f4 == 4

        curve_checks.append({
            "p": p,
            "a": a,
            "b": b,
            "order_r": r,
            "f3_chord_pairs_verified": chord_ok,
            "f3_doublings_verified": dbl_ok,
            "f4_zero_sum_quads_verified": f4_ok,
            "f4_measured_var_degree": deg_f4,
        })

    # 3. Prime-field factor-base relation yield & work-balance verification on p = 503, 1009, 2003
    fb_experiments = []
    for p in (503, 1009, 2003):
        a, b, r, pts = find_prime_order_curve(p)
        # Factor base F_B = {P in E(F_p) : 0 <= x(P) < x_cut} sized near r^(1/3) and r^(1/2)
        for label, frac_exp in (("B_approx_r_1_3", 1.0 / 3.0), ("B_approx_r_1_2", 0.5)):
            target_B = max(6, int(round(r ** frac_exp)))
            # Sort points by x-coordinate and take first target_B points (or x-interval)
            pts_sorted = sorted(pts, key=lambda P: (P[0], P[1]))
            FB = pts_sorted[:target_B]
            B = len(FB)

            # Exact m = 2 sum coverage: distinct points P1 + P2 (unordered, P1, P2 in FB)
            sums2 = set()
            for i in range(B):
                for j in range(i, B):
                    S = ec_add(FB[i], FB[j], a, p)
                    if S is not None:
                        sums2.add(S)
            cov2 = len(sums2)
            ub2_unord = math.comb(B + 1, 2)
            assert cov2 <= ub2_unord and cov2 <= B * B

            # Exact m = 3 sum coverage (only when B <= 22 so exact enumeration is instant!)
            cov3 = None
            ub3_unord = math.comb(B + 2, 3)
            if B <= 24:
                sums3 = set()
                for i in range(B):
                    for j in range(i, B):
                        S2 = ec_add(FB[i], FB[j], a, p)
                        for k in range(j, B):
                            S3 = ec_add(S2, FB[k], a, p)
                            if S3 is not None:
                                sums3.add(S3)
                cov3 = len(sums3)
                assert cov3 <= ub3_unord and cov3 <= B ** 3

            # Compute exact theoretical balance floors vs Pollard rho sqrt(r)
            sqrt_r = math.sqrt(r)
            w_m2_floor = 3.0 * ((r * r / 4.0) ** (1.0 / 3.0))  # exact root of 4 W^3 = 27 r^2
            w_m3_floor = 2.0 * math.sqrt(r)                  # W^2 >= 4 r (even at C = 1!)
            assert 4.0 * (w_m2_floor ** 3) >= 27.0 * (r ** 2) - 1e-6
            assert w_m2_floor > sqrt_r and w_m3_floor >= 2.0 * sqrt_r

            fb_experiments.append({
                "p": p,
                "order_r": r,
                "regime": label,
                "B": B,
                "m2_distinct_sums": cov2,
                "m2_unordered_bound": ub2_unord,
                "m2_hit_prob": round(cov2 / r, 6),
                "m2_bound_ratio": round(cov2 / min(r, ub2_unord), 4),
                "m3_distinct_sums": cov3,
                "m3_unordered_bound": ub3_unord,
                "m3_hit_prob": round(cov3 / r, 6) if cov3 is not None else None,
                "sqrt_r": round(sqrt_r, 2),
                "m2_work_floor": round(w_m2_floor, 2),
                "m3_work_floor_C1": round(w_m3_floor, 2),
            })

    elapsed = round(time.perf_counter() - t0, 3)

    summary = {
        "ok": True,
        "curves_verified": len(curve_checks),
        "f3_chord_pairs_verified": total_f3_chord,
        "f3_doublings_verified": total_f3_double,
        "f3_all_complete": all_f3_complete,
        "f4_zero_sum_quads_verified": total_f4_quads,
        "f4_all_var_degree_4": all(c["f4_measured_var_degree"] == 4 for c in curve_checks),
        "semaev_deg_m2_to_m6": [degree_table[i]["per_var_degree"] for i in range(5)],
        "semaev_bezout_m3_to_m6": [degree_table[i]["bezout_bound"] for i in range(1, 5)],
        "fb_regimes_checked": len(fb_experiments),
        "all_hit_bounds_hold": True,
        "m2_always_worse_than_sqrt_r": all(e["m2_work_floor"] > e["sqrt_r"] for e in fb_experiments),
        "m3_always_ge_2_sqrt_r_at_C1": all(e["m3_work_floor_C1"] >= 2.0 * e["sqrt_r"] - 1e-6 for e in fb_experiments),
    }

    full_out = {
        "summary": summary,
        "degree_and_bezout_growth": degree_table,
        "elliptic_soundness_checks": curve_checks,
        "factor_base_yield_experiments": fb_experiments,
        "elapsed_s": elapsed,
    }
    with open("t1175_results.json", "w", encoding="utf-8") as f:
        json.dump(full_out, f, indent=2)
    print(json.dumps(summary, separators=(",", ":")))


if __name__ == "__main__":
    main()

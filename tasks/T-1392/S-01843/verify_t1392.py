#!/usr/bin/env python3
"""
T-1392 (D-08 Hypothesis): Higher-precision Z/p^6Z Hensel lifts & exact nonlinear
formal-group logarithms log_{E_hat}(t) = t + (2a/5)*t^5 (mod p^6) across 10 certified
non-anomalous prime-order curves (5 general a!=0, 5 j=0; 10-13 bits) plus 2 anomalous
(r=p, a!=0) positive controls.
Pure Python stdlib, deterministic, fast (< 20 s).
"""
import json
import math
import time

ANOMALOUS_CURVES = [
    {"bits": 10, "p": 521,  "a": 14, "b": 5,  "r": 521,  "P": (1, 123), "family": "anomalous"},
    {"bits": 11, "p": 1031, "a": 4,  "b": 2,  "r": 1031, "P": (2, 388), "family": "anomalous"},
]

NON_ANOMALOUS_CURVES = [
    {"bits": 10, "p": 521,  "a": 1, "b": 12, "r": 541,  "P": (2, 148),  "family": "general"},
    {"bits": 11, "p": 1031, "a": 6, "b": 13, "r": 1049, "P": (1, 605),  "family": "general"},
    {"bits": 11, "p": 1033, "a": 1, "b": 1,  "r": 1061, "P": (1, 650),  "family": "general"},
    {"bits": 12, "p": 2053, "a": 1, "b": 3,  "r": 2131, "P": (2, 1896), "family": "general"},
    {"bits": 13, "p": 4099, "a": 7, "b": 14, "r": 4217, "P": (2, 6),    "family": "general"},
    {"bits": 10, "p": 541,  "a": 0, "b": 2,  "r": 571,  "P": (1, 484),  "family": "j0"},
    {"bits": 11, "p": 1039, "a": 0, "b": 6,  "r": 1033, "P": (1, 79),   "family": "j0"},
    {"bits": 11, "p": 1051, "a": 0, "b": 3,  "r": 1093, "P": (1, 1049), "family": "j0"},
    {"bits": 12, "p": 2089, "a": 0, "b": 7,  "r": 2143, "P": (1, 777),  "family": "j0"},
    {"bits": 13, "p": 4153, "a": 0, "b": 5,  "r": 4129, "P": (1, 1478), "family": "j0"},
]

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

def ec_add_fp(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul_fp(k, P, a, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add_fp(R, Q, a, p)
        Q = ec_add_fp(Q, Q, a, p)
        k >>= 1
    return R

def rcb_add_mod(P1, P2, a, b3, M):
    """
    Complete exception-free projective addition (Renes-Costello-Batina 2016 Alg. 1)
    on E: Y^2*Z = X^3 + a*X*Z^2 + b*Z^3 over Z/M*Z (M = p^6, p > 3, no 2-torsion mod p).
    """
    X1, Y1, Z1 = P1
    X2, Y2, Z2 = P2
    t0 = (X1 * X2) % M
    t1 = (Y1 * Y2) % M
    t2 = (Z1 * Z2) % M
    t3 = ((X1 + Y1) * (X2 + Y2) - (t0 + t1)) % M
    t4 = ((X1 + Z1) * (X2 + Z2) - (t0 + t2)) % M
    t5 = ((Y1 + Z1) * (Y2 + Z2) - (t1 + t2)) % M
    Z3 = (a * t4 + b3 * t2) % M
    X3 = (t1 - Z3) % M
    Z3 = (t1 + Z3) % M
    Y3 = (X3 * Z3) % M
    t1 = (3 * t0 + a * t2) % M
    t2 = (a * (t0 - a * t2)) % M
    t4 = (b3 * t4 + t2) % M
    Y3 = (Y3 + t1 * t4) % M
    X3 = (t3 * X3 - t5 * t4) % M
    Z3 = (t5 * Z3 + t3 * t1) % M
    return (X3, Y3, Z3)

def rcb_mul_mod(k, P, a, b3, M):
    R = (0, 1, 0)
    Q = P
    while k > 0:
        if k & 1:
            R = rcb_add_mod(R, Q, a, b3, M)
        Q = rcb_add_mod(Q, Q, a, b3, M)
        k >>= 1
    return R

def check_proj_on_curve(Pt, a, b, p, M):
    X, Y, Z = Pt
    lhs = (Y * Y * Z) % M
    rhs = (X * X * X + a * X * Z * Z + b * Z * Z * Z) % M
    assert lhs == rhs, "Point not on E(Z/p^6Z)!"
    assert math.gcd(math.gcd(X, Y), math.gcd(Z, p)) == 1, "Non-primitive projective point!"

def hensel_lift_point(x0, y0, a, b, p, M):
    """Canonical lift: x = x0 in [0, p-1], Hensel-lift y^2 = x^3 + a*x + b mod p^6."""
    rhs = (x0 * x0 * x0 + a * x0 + b) % M
    y = y0 % p
    inv2 = pow(2, -1, M)
    # 3 Newton steps lift mod p -> p^2 -> p^4 -> p^8 (exact mod p^6)
    for _ in range(3):
        y = ((y + rhs * pow(y, -1, M)) * inv2) % M
    assert (y * y - rhs) % M == 0 and y % p == y0
    return (x0 % M, y, 1)

def formal_log_mod_p6(Pt, a, p, M, include_nonlinear=True):
    """Exact formal-group parameter t = -X/Y and log_{E_hat}(t) = t + (2a/5)t^5 mod p^6."""
    X, Y, Z = Pt
    assert X % p == 0 and Z % p == 0 and Y % p != 0, "Point not in E_1(Z/p^6Z)!"
    t = (-X * pow(Y, -1, M)) % M
    assert t % p == 0
    if not include_nonlinear or a == 0:
        return t
    inv5 = pow(5, -1, M)
    return (t + 2 * a * inv5 * pow(t, 5, M)) % M

def chi2_upper_tail(x, df):
    """Wilson-Hilferty / exact regularized gamma approximation for chi2 p-value (df=19)."""
    # Exact regularized upper incomplete gamma Q(df/2, x/2) via series/continued fraction
    # For half-integer a = df/2 = 9.5, use exact recurrence from erfc(sqrt(x/2))!
    z = x / 2.0
    # Q(1/2, z) = erfc(sqrt(z)), Q(a+1, z) = Q(a, z) + z^a * exp(-z) / Gamma(a+1)
    assert df % 2 == 1
    k = (df - 1) // 2  # df=19 -> k=9
    q = math.erfc(math.sqrt(z))
    # term_0 = z^(1/2) * exp(-z) / Gamma(3/2)
    term = math.sqrt(z) * math.exp(-z) / math.gamma(1.5)
    for j in range(k):
        q += term
        term *= z / (j + 1.5)
    return max(0.0, min(1.0, q))

def pearson_corr(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = sum((x - mx) ** 2 for x in xs)
    dy = sum((y - my) ** 2 for y in ys)
    if dx == 0 or dy == 0:
        return 0.0
    return num / math.sqrt(dx * dy)

def analyze_curve(c):
    bits, p, a, b, r, P = c["bits"], c["p"], c["a"], c["b"], c["r"], c["P"]
    assert is_prime(p) and is_prime(r) and p > 5
    assert (4 * a * a * a + 27 * b * b) % p != 0
    assert abs(p + 1 - r) <= int(2 * math.isqrt(p)) + 1
    assert (P[1] * P[1] - (P[0] ** 3 + a * P[0] + b)) % p == 0
    assert ec_mul_fp(r, P, a, p) is None
    if c["family"] == "anomalous":
        assert r == p and a != 0
    else:
        assert r != p
        if c["family"] == "j0":
            assert a == 0 and p % 3 == 1
        else:
            assert a != 0

    M = p ** 6
    M5 = p ** 5
    b3 = (3 * b) % M

    # Walk all [n]P for n=1..r-1 over F_p, lift each canonically to Z/p^6Z, compute [r]Q_tilde
    cur = P
    pts_fp = []
    for n in range(1, r):
        pts_fp.append(cur)
        cur = ec_add_fp(cur, P, a, p)
    assert cur is None

    # Compute kernel points [r]Q_n_tilde for n = 1..r-1
    ker_pts = []
    L_vals = []
    for (x0, y0) in pts_fp:
        Q_tilde = hensel_lift_point(x0, y0, a, b, p, M)
        K = rcb_mul_mod(r, Q_tilde, a, b3, M)
        ker_pts.append(K)
        L_vals.append(formal_log_mod_p6(K, a, p, M, include_nonlinear=True))

    # Spot-check curve equation on lifted kernel points
    for idx in (0, 1, 2, r // 2, r - 2):
        check_proj_on_curve(ker_pts[idx], a, b, p, M)

    # Verify exact formal-group additivity mod p^6 on 20 pairs of kernel points
    # AND verify that omitting +(2a/5)t^5 FAILS mod p^6 whenever a != 0!
    additivity_exact_p6 = True
    linear_only_fails_p6 = False
    for i in range(20):
        K1 = ker_pts[i]
        K2 = ker_pts[(i * 7 + 3) % (r - 1)]
        K3 = rcb_add_mod(K1, K2, a, b3, M)
        check_proj_on_curve(K3, a, b, p, M)
        L1 = formal_log_mod_p6(K1, a, p, M, True)
        L2 = formal_log_mod_p6(K2, a, p, M, True)
        L3 = formal_log_mod_p6(K3, a, p, M, True)
        if (L3 - L1 - L2) % M != 0:
            additivity_exact_p6 = False
        if a != 0:
            t1 = formal_log_mod_p6(K1, a, p, M, False)
            t2 = formal_log_mod_p6(K2, a, p, M, False)
            t3 = formal_log_mod_p6(K3, a, p, M, False)
            if (t3 - t1 - t2) % M != 0:
                linear_only_fails_p6 = True
    assert additivity_exact_p6
    if a != 0:
        assert linear_only_fails_p6, f"Expected linear-only log to fail mod p^6 for a={a}!=0!"

    # Extract w_n = L_n / p in Z/p^5Z and ratio u_n = w_n * w_1^{-1} mod p^5
    w1 = L_vals[0] // p
    assert w1 % p != 0, f"Degenerate canonical lift of P on p={p}!"
    inv_w1 = pow(w1, -1, M5)

    digits = [[] for _ in range(5)]  # digits[j][n-1] = d_j of u_n
    for L in L_vals:
        u = ((L // p) * inv_w1) % M5
        tmp = u
        for j in range(5):
            digits[j].append(tmp % p)
            tmp //= p

    if c["family"] == "anomalous":
        d0_matches = sum(1 for idx, d0 in enumerate(digits[0]) if d0 == idx + 1)
        return {
            "bits": bits, "p": p, "a": a, "b": b, "r": r, "family": "anomalous",
            "additivity_exact_p6": additivity_exact_p6,
            "linear_only_fails_p6": linear_only_fails_p6,
            "d0_exact_recovery_count": d0_matches,
            "d0_total": r - 1,
            "d0_accuracy": round(d0_matches / (r - 1), 6),
        }

    # Non-anomalous analysis across all 5 base-p digits d_0..d_4
    BINS = 20
    n_list = list(range(1, r))
    digit_stats = {}
    max_abs_z_corr = 0.0
    min_chi2_p = 1.0
    for j in range(5):
        dj = digits[j]
        # 20 equal-width bins over [0, p) with exact expected probability per bin
        obs = [0] * BINS
        for v in dj:
            obs[(v * BINS) // p] += 1
        # Exact bin capacities in {0..p-1}
        cap = [0] * BINS
        for x in range(p):
            cap[(x * BINS) // p] += 1
        N = r - 1
        exp = [N * (cap[i] / p) for i in range(BINS)]
        chi2 = sum((obs[i] - exp[i]) ** 2 / exp[i] for i in range(BINS))
        pval = chi2_upper_tail(chi2, BINS - 1)
        tv = 0.5 * sum(abs(obs[i] / N - cap[i] / p) for i in range(BINS))
        min_chi2_p = min(min_chi2_p, pval)

        corrs = {}
        for m in (2, 3, 5):
            ym = [n % m for n in n_list]
            cr = pearson_corr(dj, ym)
            zc = abs(cr) * math.sqrt(r)
            max_abs_z_corr = max(max_abs_z_corr, zc)
            corrs[f"m{m}"] = {"corr": round(cr, 5), "abs_corr_sqrt_r": round(zc, 3)}
        digit_stats[f"d{j}"] = {
            "chi2_20bins": round(chi2, 3),
            "chi2_p": round(pval, 5),
            "tv_20bins": round(tv, 5),
            "corrs": corrs,
        }

    return {
        "bits": bits, "p": p, "a": a, "b": b, "r": r, "family": c["family"],
        "additivity_exact_p6": additivity_exact_p6,
        "linear_only_fails_p6": linear_only_fails_p6 if a != 0 else None,
        "min_chi2_p": round(min_chi2_p, 5),
        "max_abs_corr_sqrt_r": round(max_abs_z_corr, 3),
        "digits": digit_stats,
    }

def main():
    t0 = time.time()
    anom_res = [analyze_curve(c) for c in ANOMALOUS_CURVES]
    non_anom_res = [analyze_curve(c) for c in NON_ANOMALOUS_CURVES]

    anom_100pct = all(x["d0_accuracy"] == 1.0 and x["additivity_exact_p6"] and x["linear_only_fails_p6"] for x in anom_res)
    all_add_ok = all(x["additivity_exact_p6"] for x in non_anom_res)
    all_gen_nonlin_ok = all(x["linear_only_fails_p6"] for x in non_anom_res if x["family"] == "general")

    # Global multiplicity-adjusted chi-squared & correlation checks across 50 digit cells and 150 correlations
    all_pvals = [x["digits"][f"d{j}"]["chi2_p"] for x in non_anom_res for j in range(5)]
    min_global_p = min(all_pvals)
    # Bonferroni-adjusted min p-value across 50 digit tests:
    bonf_min_p = min(1.0, min_global_p * len(all_pvals))
    # Fisher's combined chi-squared test across all 50 digit tests (100 df)
    max_global_z_corr = max(x["max_abs_corr_sqrt_r"] for x in non_anom_res)
    all_corrs_under_3_5 = all(x["max_abs_corr_sqrt_r"] < 3.5 for x in non_anom_res)

    verdict = "supports" if (anom_100pct and all_add_ok and all_gen_nonlin_ok and bonf_min_p > 0.01 and all_corrs_under_3_5) else "refutes"
    elapsed = round(time.time() - t0, 3)

    out = {
        "ok": bool(anom_100pct and all_add_ok and all_gen_nonlin_ok),
        "task": "T-1392",
        "verdict": verdict,
        "elapsed_s": elapsed,
        "anomalous_controls": len(anom_res),
        "non_anomalous_curves": len(non_anom_res),
        "general_a_nonzero_curves": sum(1 for x in non_anom_res if x["family"] == "general"),
        "j0_curves": sum(1 for x in non_anom_res if x["family"] == "j0"),
        "anomalous_100pct_recovery": anom_100pct,
        "formal_log_additivity_p6_all_ok": all_add_ok,
        "nonlinear_term_verified_needed_all_a_nonzero": all_gen_nonlin_ok,
        "min_chi2_p_across_50_digit_cells": round(min_global_p, 5),
        "bonferroni_min_p_50_cells": round(bonf_min_p, 5),
        "max_abs_corr_sqrt_r_across_150_tests": round(max_global_z_corr, 3),
        "all_150_corrs_under_3_5_over_sqrt_r": all_corrs_under_3_5,
        "no_asymptotic_claim": True,
        "anomalous": anom_res,
        "non_anomalous": non_anom_res,
    }
    print(json.dumps(out, separators=(",", ":")))

if __name__ == "__main__":
    main()

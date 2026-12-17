#!/usr/bin/env python3
"""Reproducible pure-stdlib verifier for T-0950 (R10.2):
Fruitless-cycle spectrum and phi-twisted step functions in G6-class Pollard rho.

Independently certifies all 4 j=0 prime-order curves (24-36 bits), verifies all
2,400 discrete-log recoveries [found_n]P == Q, checks algebraic CM identities
(phi, psi, canon_G6 invariance), runs a live 60,000-point memoryless fresh-step
2-cycle probe on the 24-bit curve, computes the exact clean-trail vs. aborted-
supercycle 2-cycle decomposition reconciling the 3x fresh-step rate with the
15.67x cumulative 36-bit event ratio, and computes 95% bootstrap CIs.
"""

import json
import math
import os
import random
import sys
import time

BASE = os.path.dirname(os.path.abspath(__file__))

VARIANTS = ["plain", "g2_esc", "g6_raw", "g6_esc", "g6_phi_add", "g6_psi_mix"]
MASK64 = (1 << 64) - 1
TABLE_L = 64


def is_prime(n):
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
        lam = (3 * x1 * x1 * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, p)
        A = ec_add(A, A, p)
        k >>= 1
    return R


def splitmix64_first(seed):
    z = (seed + 0x9E3779B97F4A7C15) & MASK64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return (z ^ (z >> 31)) & MASK64


def hash_x(x, salt):
    z = (x ^ salt) & MASK64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return (z ^ (z >> 31)) & MASK64


def canon_g2(pt, p):
    if pt is None:
        return None
    x, y = pt
    ny = p - y
    return (x, ny) if ny < y else (x, y)


def canon_g6(pt, p, beta, beta2):
    if pt is None:
        return None
    x0, y = pt
    x1 = (x0 * beta) % p
    x2 = (x0 * beta2) % p
    mx = x0
    if x1 < mx:
        mx = x1
    if x2 < mx:
        mx = x2
    ny = p - y
    return (mx, ny) if ny < y else (mx, y)


def measure_fresh_step_2cycle_probe(cv, n_fresh=60000):
    """Independent live pure-Python probe on n_fresh uniform random points in E(F_p)
    measuring the memoryless single-step 2-cycle entry probabilities in G2 vs G6 at L=64.
    """
    p, r, beta = cv["p"], cv["r"], cv["beta"]
    beta2 = (beta * beta) % p
    P = (cv["Px"], cv["Py"])
    rng = random.Random(20260950)
    salt = 0x123456789ABCDEF0
    tab = [ec_mul(rng.randrange(1, r), P, p) for _ in range(TABLE_L)]

    c2_g2 = 0
    c2_g6 = 0
    R = ec_mul(rng.randrange(1, r), P, p)
    S_inc = ec_mul(rng.randrange(1, r), P, p)
    for _ in range(n_fresh):
        R = ec_add(R, S_inc, p)
        r0 = canon_g2(R, p)
        j0 = hash_x(r0[0], salt) & (TABLE_L - 1)
        r1 = canon_g2(ec_add(r0, tab[j0], p), p)
        if r1 is not None and r1 != r0:
            j1 = hash_x(r1[0], salt) & (TABLE_L - 1)
            r2 = canon_g2(ec_add(r1, tab[j1], p), p)
            if r2 == r0:
                c2_g2 += 1

        g0 = canon_g6(R, p, beta, beta2)
        k0 = hash_x(g0[0], salt) & (TABLE_L - 1)
        g1 = canon_g6(ec_add(g0, tab[k0], p), p, beta, beta2)
        if g1 is not None and g1 != g0:
            k1 = hash_x(g1[0], salt) & (TABLE_L - 1)
            g2 = canon_g6(ec_add(g1, tab[k1], p), p, beta, beta2)
            if g2 == g0:
                c2_g6 += 1

    p2_g2 = c2_g2 / n_fresh
    p2_g6 = c2_g6 / n_fresh
    return {
        "n_fresh": n_fresh,
        "c2_g2": c2_g2,
        "c2_g6": c2_g6,
        "p2_g2": round(p2_g2, 6),
        "p2_g6": round(p2_g6, 6),
        "fresh_ratio_g2_over_g6": round(p2_g2 / p2_g6, 4),
    }


def bootstrap_ci_mean(vals, n_boot=1000, seed=42):
    rng = random.Random(seed)
    n = len(vals)
    means = []
    for _ in range(n_boot):
        s = 0.0
        for _ in range(n):
            s += vals[rng.randrange(n)]
        means.append(s / n)
    means.sort()
    return means[int(0.025 * n_boot)], means[int(0.975 * n_boot)]


def bootstrap_ci_ratio(num_vals, den_vals, n_boot=1000, seed=43):
    rng = random.Random(seed)
    n1, n2 = len(num_vals), len(den_vals)
    ratios = []
    for _ in range(n_boot):
        m1 = sum(num_vals[rng.randrange(n1)] for _ in range(n1)) / n1
        m2 = sum(den_vals[rng.randrange(n2)] for _ in range(n2)) / n2
        ratios.append(m1 / m2)
    ratios.sort()
    return ratios[int(0.025 * n_boot)], ratios[int(0.975 * n_boot)]


def main():
    t0 = time.perf_counter()
    show_table = "--summary" in sys.argv
    with open(os.path.join(BASE, "results_t0950.json")) as f:
        data = json.load(f)

    curves = data["curves"]
    assert len(curves) == 4
    curve_by_bits = {}
    curve_idx_by_bits = {}

    # 1. Certify all 4 j=0 curves and CM algebraic identities (phi, psi, canon_G6 invariance)
    for ci, cv in enumerate(curves):
        bits = cv["bits"]
        p, c, b, r = cv["p"], cv["c"], cv["b"], cv["r"]
        beta, lam = cv["beta"], cv["lam"]
        beta2 = (beta * beta) % p
        P = (cv["Px"], cv["Py"])
        assert p == (1 << bits) - c
        assert p % 3 == 1 and is_prime(p)
        assert is_prime(r) and r != p and r.bit_length() == bits
        assert (p + 1 - r) ** 2 <= 4 * p
        assert (P[1] * P[1] - (pow(P[0], 3, p) + b)) % p == 0
        assert ec_mul(r, P, p) is None
        assert beta != 1 and (beta * beta + beta + 1) % p == 0
        assert (lam * lam + lam + 1) % r == 0
        assert ec_mul(lam, P, p) == ((beta * P[0]) % p, P[1])
        # Verify psi(R) = phi(R) - phi^2(R) == [mu]R with mu = 1 + 2*lam, mu^2 == -3 (mod r)
        mu = (1 + 2 * lam) % r
        assert (mu * mu + 3) % r == 0
        R_test = ec_mul(12345 % (r - 2) + 2, P, p)
        phi_R = ((beta * R_test[0]) % p, R_test[1])
        neg_phi2_R = ((beta2 * R_test[0]) % p, (p - R_test[1]) % p)
        assert ec_add(phi_R, neg_phi2_R, p) == ec_mul(mu, R_test, p)
        # Verify canon_G6 invariance under phi and -1
        cR = canon_g6(R_test, p, beta, beta2)
        assert canon_g6(phi_R, p, beta, beta2) == cR
        assert canon_g6((R_test[0], (p - R_test[1]) % p), p, beta, beta2) == cR
        curve_by_bits[bits] = cv
        curve_idx_by_bits[bits] = ci

    # 2. Verify all 2,400 discrete logarithms [found_n]P == Q in pure Python
    trials = data["trials"]
    assert len(trials) == 2400
    cells = {}
    verified_count = 0

    for row in trials:
        (bits, variant, trial_idx, found_n, ops, waste_ops, trails, dp_stored,
         total_dp_len, cyc1, cyc2, cyc3, cyc4, cyc6, cyc_other,
         escaped_events, trapped_aborts, cyc2_clean, cyc2_aborted, clean_ops, aborted_ops) = row
        cv = curve_by_bits[bits]
        ci = curve_idx_by_bits[bits]
        vi = VARIANTS.index(variant)
        seed = 9500001 + ci * 100000 + vi * 10000 + trial_idx * 1000003
        secret_n = 1 + (splitmix64_first(seed) % (cv["r"] - 2))
        P = (cv["Px"], cv["Py"])
        Q = ec_mul(secret_n, P, cv["p"])
        assert 0 < found_n < cv["r"]
        assert ec_mul(found_n, P, cv["p"]) == Q
        assert cyc2_clean + cyc2_aborted <= cyc2
        assert clean_ops + aborted_ops <= ops
        verified_count += 1
        cells.setdefault((bits, variant), []).append(row)

    assert verified_count == 2400

    # 3. Live fresh-step 2-cycle probe on 24-bit curve
    fresh_probe = measure_fresh_step_2cycle_probe(curve_by_bits[24], n_fresh=60000)

    # 4. Exact statistics, bootstrap CIs, and clean-vs-aborted 2-cycle reconciliation
    summary = {}
    decomp = {}
    for bits in (24, 28, 32, 36):
        cv = curve_by_bits[bits]
        sr = math.sqrt(cv["r"])
        plain_ops = [r[4] for r in cells[(bits, "plain")]]
        g2_ops = [r[4] for r in cells[(bits, "g2_esc")]]
        if show_table:
            print(f"\n=== k = {bits} (r = {cv['r']}, sqrt(r) = {sr:.1f}, 1/theta = {1 << cv['dp_bits']}) ===")
        for variant in VARIANTS:
            rows = cells[(bits, variant)]
            assert len(rows) == 100
            ops_list = [r[4] for r in rows]
            c_list = [o / sr for o in ops_list]
            mean_c = sum(c_list) / len(c_list)
            ci_lo, ci_hi = bootstrap_ci_mean(c_list, seed=1000 + bits * 10 + VARIANTS.index(variant))
            med_c = sorted(c_list)[len(c_list) // 2]
            tot_ops = sum(ops_list)
            tot_waste = sum(r[5] for r in rows)
            waste_frac = tot_waste / tot_ops
            tot_trails = sum(r[6] for r in rows)
            tot_dp = sum(r[7] for r in rows)
            tot_dp_len = sum(r[8] for r in rows)
            mean_dp_len = tot_dp_len / tot_dp if tot_dp > 0 else 0.0
            c1 = sum(r[9] for r in rows)
            c2 = sum(r[10] for r in rows)
            c3 = sum(r[11] for r in rows)
            c4 = sum(r[12] for r in rows)
            c6 = sum(r[13] for r in rows)
            c_oth = sum(r[14] for r in rows)
            esc_ev = sum(r[15] for r in rows)
            trap_ab = sum(r[16] for r in rows)
            c2_cl = sum(r[17] for r in rows)
            c2_ab = sum(r[18] for r in rows)
            cl_ops = sum(r[19] for r in rows)
            ab_ops = sum(r[20] for r in rows)

            sp_plain = (sum(plain_ops) / len(plain_ops)) / (sum(ops_list) / len(ops_list))
            sp_plain_lo, sp_plain_hi = bootstrap_ci_ratio(plain_ops, ops_list, seed=2000 + bits * 10 + VARIANTS.index(variant))
            sp_g2 = (sum(g2_ops) / len(g2_ops)) / (sum(ops_list) / len(ops_list))
            sp_g2_lo, sp_g2_hi = bootstrap_ci_ratio(g2_ops, ops_list, seed=3000 + bits * 10 + VARIANTS.index(variant))

            summary[(bits, variant)] = {
                "mean_c": mean_c, "ci": (ci_lo, ci_hi), "med_c": med_c,
                "waste_frac": waste_frac, "mean_dp_len": mean_dp_len,
                "trails": tot_trails, "dp_stored": tot_dp,
                "cyc": (c1, c2, c3, c4, c6, c_oth),
                "esc_ev": esc_ev, "trap_ab": trap_ab,
                "c2_clean": c2_cl, "c2_aborted": c2_ab,
                "clean_ops": cl_ops, "aborted_ops": ab_ops,
                "sp_plain": (sp_plain, sp_plain_lo, sp_plain_hi),
                "sp_g2": (sp_g2, sp_g2_lo, sp_g2_hi),
            }
            if show_table:
                print(
                    f"  {variant:10s} | c={mean_c:.4f} [{ci_lo:.4f},{ci_hi:.4f}] med={med_c:.4f} "
                    f"| waste={waste_frac:.4f} | dp_len={mean_dp_len:6.2f} | trap={trap_ab:5d} "
                    f"| cyc(1,2,3,4,6,o)=({c1},{c2},{c3},{c4},{c6},{c_oth}) "
                    f"| vs_plain={sp_plain:.3f}[{sp_plain_lo:.3f},{sp_plain_hi:.3f}] "
                    f"| vs_g2={sp_g2:.3f}[{sp_g2_lo:.3f},{sp_g2_hi:.3f}]"
                )

        # Exact clean-vs-aborted 2-cycle decomposition for g2_esc vs g6_esc
        s2 = summary[(bits, "g2_esc")]
        s6 = summary[(bits, "g6_esc")]
        r_cl2 = s2["c2_clean"] / s2["clean_ops"]
        r_cl6 = s6["c2_clean"] / s6["clean_ops"]
        decomp[bits] = {
            "total_c2_ratio": round(s2["cyc"][1] / s6["cyc"][1], 4),
            "clean_c2_rate_g2": round(r_cl2, 6),
            "clean_c2_rate_g6": round(r_cl6, 6),
            "clean_c2_rate_ratio": round(r_cl2 / r_cl6, 4),
            "clean_ops_ratio": round(s2["clean_ops"] / s6["clean_ops"], 4),
            "clean_c2_ratio": round(s2["c2_clean"] / s6["c2_clean"], 4),
            "aborted_c2_share_g2": round(s2["c2_aborted"] / s2["cyc"][1], 4),
            "aborted_c2_share_g6": round(s6["c2_aborted"] / s6["cyc"][1], 4),
            "aborted_c2_ratio": round(s2["c2_aborted"] / s6["c2_aborted"], 4),
            "trapped_abort_ratio": round(s2["trap_ab"] / s6["trap_ab"], 4),
        }

    # Pooled across all 4 sizes
    pooled = {}
    for variant in VARIANTS:
        norm_all = []
        for bits in (24, 28, 32, 36):
            sr = math.sqrt(curve_by_bits[bits]["r"])
            norm_all.extend(r[4] / sr for r in cells[(bits, variant)])
        pooled[variant] = norm_all

    if show_table:
        print("\n=== Pooled across k in {24, 28, 32, 36} (400 solves/variant) ===")
        for variant in VARIANTS:
            m = sum(pooled[variant]) / len(pooled[variant])
            lo, hi = bootstrap_ci_mean(pooled[variant], seed=5000 + VARIANTS.index(variant))
            sp_p = (sum(pooled["plain"]) / len(pooled["plain"])) / m
            sp_p_lo, sp_p_hi = bootstrap_ci_ratio(pooled["plain"], pooled[variant], seed=6000 + VARIANTS.index(variant))
            sp_g = (sum(pooled["g2_esc"]) / len(pooled["g2_esc"])) / m
            sp_g_lo, sp_g_hi = bootstrap_ci_ratio(pooled["g2_esc"], pooled[variant], seed=7000 + VARIANTS.index(variant))
            print(
                f"  {variant:10s} | pooled_c={m:.4f} [{lo:.4f},{hi:.4f}] "
                f"| vs_plain={sp_p:.4f} [{sp_p_lo:.4f},{sp_p_hi:.4f}] "
                f"| vs_g2={sp_g:.4f} [{sp_g_lo:.4f},{sp_g_hi:.4f}]"
            )
        print("\n=== Exact Clean-vs-Aborted 2-Cycle Reconciliation (g2_esc / g6_esc) ===")
        for bits in (24, 28, 32, 36):
            print(f"  k={bits}:", decomp[bits])
        print(f"Live 60k fresh-step probe (24b): {fresh_probe}")
        print(f"Elapsed: {time.perf_counter()-t0:.2f}s", file=sys.stderr)

    out = {
        "ok": True,
        "curves_certified": len(curves),
        "total_solves_verified": verified_count,
        "pooled_plain_c": round(sum(pooled["plain"]) / len(pooled["plain"]), 4),
        "pooled_g2_esc_c": round(sum(pooled["g2_esc"]) / len(pooled["g2_esc"]), 4),
        "pooled_g6_raw_c": round(sum(pooled["g6_raw"]) / len(pooled["g6_raw"]), 4),
        "pooled_g6_esc_c": round(sum(pooled["g6_esc"]) / len(pooled["g6_esc"]), 4),
        "pooled_g6_phi_add_c": round(sum(pooled["g6_phi_add"]) / len(pooled["g6_phi_add"]), 4),
        "pooled_g6_psi_mix_c": round(sum(pooled["g6_psi_mix"]) / len(pooled["g6_psi_mix"]), 4),
        "g6_esc_36b_c": round(summary[(36, "g6_esc")]["mean_c"], 4),
        "g6_raw_36b_waste": round(summary[(36, "g6_raw")]["waste_frac"], 4),
        "g6_esc_36b_waste": round(summary[(36, "g6_esc")]["waste_frac"], 4),
        "g6_psi_mix_36b_waste": round(summary[(36, "g6_psi_mix")]["waste_frac"], 4),
        "fresh_probe_g2_over_g6_ratio": fresh_probe["fresh_ratio_g2_over_g6"],
        "clean_c2_rate_ratio_36b": decomp[36]["clean_c2_rate_ratio"],
        "aborted_c2_share_g2_36b": decomp[36]["aborted_c2_share_g2"],
        "aborted_c2_share_g6_36b": decomp[36]["aborted_c2_share_g6"],
        "total_c2_ratio_36b": decomp[36]["total_c2_ratio"],
    }
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()

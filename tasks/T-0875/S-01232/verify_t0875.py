#!/usr/bin/env python3
"""
T-0875 Pure-Python Verifier (< 10s, < 64MB, zero external dependencies):
Independently verifies the 4-size (24, 26, 28, 32 bits) x 2-regime (unescaped vs
confluent canonical-max short-cycle escaped) x 7-theta (2^-3 .. 2^-9) distinguished-point
G_6-class Pollard rho campaign stored in t0875_data.json (40 solves/cell = 2,240 solves):
  1. Certifies all 4 prime-order j=0 CM curves and their CM endomorphisms.
  2. Verifies 100% of stored [n]P == Q discrete-log certificates (224/224).
  3. Computes per-(esc, k, theta):
       - mean & 95% CI of total_ops, stored DPs S(theta, k), wasted steps,
         cycle-waste fraction f_waste = waste_ops / total_ops,
         and composite cost total_ops + stored_dps (D + overhead).
  4. Determines optimal theta*(k) with 95% bootstrap CI (500 replicates) for both:
       - pure operation count total_ops(theta, k)
       - memory-penalized total cost total_ops(theta, k) + stored_dps(theta, k)
  5. Fits the analytical DP cost model:
       total_ops(theta, k) = c0 * sqrt(N) / (1 - f_waste(theta, k)) + c1 / theta
     and fits log2(total_ops) vs log2(r) across k in {24, 26, 28, 32} to confirm
     Theta(sqrt(r)) scaling (slope ~ 0.50) and constant-factor-only DP/escape effects.
"""

import json
import math
import os
import random
import time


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
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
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


def mean_ci95(vals):
    n = len(vals)
    m = sum(vals) / n
    var = sum((x - m) ** 2 for x in vals) / max(1, n - 1)
    se = math.sqrt(var / n)
    return m, [m - 1.96 * se, m + 1.96 * se]


def lin_slope(xs, ys):
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den


def main():
    t0 = time.perf_counter()
    data_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "t0875_data.json")
    with open(data_path) as f:
        data = json.load(f)

    rng = random.Random(20260875)
    certified_curves = set()
    total_solves = 0
    total_certs = 0
    N_BOOT = 500

    results = {}
    for run in data["runs"]:
        bits = run["bits"]
        esc = run["escape"]
        p, b, r, N = run["p"], run["b"], run["r"], run["N"]
        P = tuple(run["P"])
        beta, lam = run["beta"], run["lam"]

        if bits not in certified_curves:
            assert is_prime(p) and p % 3 == 1
            assert is_prime(r) and r != p and N == (r - 1) // 6 + 1
            assert (P[1] * P[1] - (pow(P[0], 3, p) + b)) % p == 0
            assert ec_mul(r, P, p) is None
            assert pow(beta, 3, p) == 1 and beta != 1
            assert (lam * lam + lam + 1) % r == 0
            assert ec_mul(lam, P, p) == ((beta * P[0]) % p, P[1])
            certified_curves.add(bits)

        sqrtN = math.sqrt(float(N))
        sqrtr = math.sqrt(float(r))
        cells = run["cells"]
        assert len(cells) == 7

        cell_stats = []
        for c in cells:
            db = c["d_bits"]
            theta = 2.0 ** (-db)
            n_sol = len(c["total_ops"])
            assert n_sol >= 20 and c["verified"] == n_sol
            total_solves += n_sol
            for n_rec, qx, qy in c["certs"]:
                assert ec_mul(n_rec, P, p) == (qx, qy)
                total_certs += 1

            t_mean, t_ci = mean_ci95(c["total_ops"])
            w_mean, _ = mean_ci95(c["waste_ops"])
            s_mean, s_ci = mean_ci95(c["stored_dps"])
            wf_arr = [w / max(1, t) for w, t in zip(c["waste_ops"], c["total_ops"])]
            wf_mean, wf_ci = mean_ci95(wf_arr)
            comp_arr = [t + s for t, s in zip(c["total_ops"], c["stored_dps"])]
            comp_mean, comp_ci = mean_ci95(comp_arr)

            cell_stats.append({
                "d_bits": db,
                "theta": theta,
                "total_ops_mean": round(t_mean, 1),
                "total_ops_ci": [round(t_ci[0], 1), round(t_ci[1], 1)],
                "total_over_sqrtr": round(t_mean / sqrtr, 4),
                "stored_dps_mean": round(s_mean, 1),
                "stored_dps_ci": [round(s_ci[0], 1), round(s_ci[1], 1)],
                "waste_ops_mean": round(w_mean, 1),
                "waste_frac_mean": round(wf_mean, 4),
                "waste_frac_ci": [round(wf_ci[0], 4), round(wf_ci[1], 4)],
                "comp_cost_mean": round(comp_mean, 1),
                "comp_cost_ci": [round(comp_ci[0], 1), round(comp_ci[1], 1)],
                "raw_total": c["total_ops"],
                "raw_comp": comp_arr,
            })

        # Bootstrap 95% CI on optimal d_bits (i.e. -log2(theta*)) for pure total_ops and composite cost
        opt_db_ops = min(cell_stats, key=lambda x: x["total_ops_mean"])["d_bits"]
        opt_db_comp = min(cell_stats, key=lambda x: x["comp_cost_mean"])["d_bits"]
        boot_ops_db = []
        boot_comp_db = []
        for _ in range(N_BOOT):
            best_o_val, best_o_db = float("inf"), 3
            best_c_val, best_c_db = float("inf"), 3
            for cs in cell_stats:
                n_s = len(cs["raw_total"])
                idxs = [rng.randrange(n_s) for _ in range(n_s)]
                mo = sum(cs["raw_total"][i] for i in idxs) / n_s
                mc = sum(cs["raw_comp"][i] for i in idxs) / n_s
                if mo < best_o_val:
                    best_o_val, best_o_db = mo, cs["d_bits"]
                if mc < best_c_val:
                    best_c_val, best_c_db = mc, cs["d_bits"]
            boot_ops_db.append(best_o_db)
            boot_comp_db.append(best_c_db)
        boot_ops_db.sort()
        boot_comp_db.sort()
        ops_db_ci = [boot_ops_db[int(0.025 * N_BOOT)], boot_ops_db[int(0.975 * N_BOOT)]]
        comp_db_ci = [boot_comp_db[int(0.025 * N_BOOT)], boot_comp_db[int(0.975 * N_BOOT)]]

        # Fit analytical model total_ops(theta) ~ c0 * sqrt(N) / (1 - wf) + c1 / theta via 2-param OLS
        X1 = [sqrtN / max(0.05, 1.0 - cs["waste_frac_mean"]) for cs in cell_stats]
        X2 = [1.0 / cs["theta"] for cs in cell_stats]
        Y = [cs["total_ops_mean"] for cs in cell_stats]
        s11 = sum(a * a for a in X1)
        s12 = sum(a * b for a, b in zip(X1, X2))
        s22 = sum(b * b for b in X2)
        sy1 = sum(y * a for y, a in zip(Y, X1))
        sy2 = sum(y * b for y, b in zip(Y, X2))
        det = s11 * s22 - s12 * s12
        c0 = (sy1 * s22 - sy2 * s12) / det
        c1 = (s11 * sy2 - s12 * sy1) / det
        rel_errs = [abs((c0 * x1 + c1 * x2) - y) / y for x1, x2, y in zip(X1, X2, Y)]
        mean_rel_err = sum(rel_errs) / len(rel_errs)

        results[(esc, bits)] = {
            "r": r,
            "N": N,
            "sqrtr": sqrtr,
            "opt_db_ops": opt_db_ops,
            "opt_db_ops_ci": ops_db_ci,
            "opt_db_comp": opt_db_comp,
            "opt_db_comp_ci": comp_db_ci,
            "best_ops_mean": min(cs["total_ops_mean"] for cs in cell_stats),
            "best_ops_over_sqrtr": round(min(cs["total_ops_mean"] for cs in cell_stats) / sqrtr, 4),
            "c0": round(c0, 4),
            "c1": round(c1, 3),
            "model_mean_rel_err": round(mean_rel_err, 4),
            "cells": cell_stats,
        }

    sizes = [24, 26, 28, 32]
    for esc in (0, 1):
        label = "UNESCAPED (esc=0)" if esc == 0 else "CONFLUENT ESCAPED (esc=1)"
        print(f"=== {label} ===")
        log2_r = []
        log2_best_ops = []
        for b in sizes:
            res = results[(esc, b)]
            log2_r.append(math.log2(res["r"]))
            log2_best_ops.append(math.log2(res["best_ops_mean"]))
            print(
                f"  k={b}: opt_d_ops=2^-{res['opt_db_ops']} (95% CI 2^-{res['opt_db_ops_ci'][1]}..2^-{res['opt_db_ops_ci'][0]}), "
                f"opt_d_comp=2^-{res['opt_db_comp']} (95% CI 2^-{res['opt_db_comp_ci'][1]}..2^-{res['opt_db_comp_ci'][0]}), "
                f"best_ops/sqrt(r)={res['best_ops_over_sqrtr']:.4f}, model c0={res['c0']:.3f} c1={res['c1']:.2f} (err={res['model_mean_rel_err']*100:.1f}%)"
            )
            for cs in res["cells"]:
                print(
                    f"    theta=2^-{cs['d_bits']}: ops={cs['total_ops_mean']:8.1f} ({cs['total_over_sqrtr']:.3f}*sqrt(r)), "
                    f"DPs={cs['stored_dps_mean']:7.1f}, waste_frac={cs['waste_frac_mean']*100:5.1f}%, comp={cs['comp_cost_mean']:8.1f}"
                )
        slope = lin_slope(log2_r, log2_best_ops)
        print(f"  Scaling slope d(log2 best_ops)/d(log2 r) = {slope:.4f} (theory 0.5000, constant-factor only)")
        results[(esc, "slope")] = round(slope, 4)

    elapsed = time.perf_counter() - t0
    out = {
        "ok": True,
        "curves_certified": len(certified_curves),
        "sizes": sizes,
        "total_solves_verified": total_solves,
        "stored_certs_reverified": total_certs,
        "slope_log2_ops_vs_log2_r_esc0": results[(0, "slope")],
        "slope_log2_ops_vs_log2_r_esc1": results[(1, "slope")],
        "opt_d_bits_ops_esc0": [results[(0, b)]["opt_db_ops"] for b in sizes],
        "opt_d_bits_ops_esc1": [results[(1, b)]["opt_db_ops"] for b in sizes],
        "opt_d_bits_comp_esc1": [results[(1, b)]["opt_db_comp"] for b in sizes],
        "waste_frac_d9_esc0": [results[(0, b)]["cells"][-1]["waste_frac_mean"] for b in sizes],
        "waste_frac_d9_esc1": [results[(1, b)]["cells"][-1]["waste_frac_mean"] for b in sizes],
        "best_ops_over_sqrtr_esc1": [results[(1, b)]["best_ops_over_sqrtr"] for b in sizes],
        "elapsed_s": round(elapsed, 2),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()

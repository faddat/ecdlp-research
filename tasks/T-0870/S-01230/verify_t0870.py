#!/usr/bin/env python3
"""
T-0870 Pure-Python Verifier (< 25s, < 64MB, zero external dependencies):
Independently verifies the 3-regime (esc0, esc2, esc_full) x 4-size (24, 26, 28, 32 bits)
x 2-family (general G_2 vs j=0 CM G_6) shared-table campaign stored in t0870_data.json:
  1. Certifies all 8 prime-order curves and CM endomorphisms.
  2. Verifies 100% of all stored discrete-log certificates [n]P == Q.
  3. Fits c_hit by binomial MLE on empirical first-walk hit probabilities
       P_hit(D) = 1 - exp(-c_hit * D / sqrt(N))
     with 400-replicate bootstrap 95% CIs per (regime, family, size).
  4. Fits c_total by least squares on log(total) in
       total(D) = D + M*(N/D)/(1 - exp(-c_total * D / sqrt(N)))
     with RMS log error and optimal rho* = D/sqrt(MN).
  5. Computes log2-slopes per bit of c_hit and ratio c_hit(CM)/c_hit(general) with
     400-replicate bootstrap 95% CIs, plus exact cycle-trap histograms (2-cycle, 3-cycle,
     4-cycle, other, timeout) to test the hypothesis directly.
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
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, a, p)
        A = ec_add(A, A, a, p)
        k >>= 1
    return R


def fit_c_total_log_ls(cells_data, N: float):
    sqrtN = math.sqrt(N)

    def loss(logc: float) -> float:
        c = math.exp(logc)
        sse = 0.0
        for D, M, obs_gmean in cells_data:
            x = c * D / sqrtN
            phit = -math.expm1(-x) if x < 40.0 else 1.0
            if phit < 1e-15:
                phit = 1e-15
            pred = D + M * (N / D) / phit
            err = math.log(obs_gmean) - math.log(pred)
            sse += err * err
        return sse

    best_lc = 0.0
    best_sse = float("inf")
    for i in range(131):
        lc = -8.0 + 13.0 * i / 130.0
        v = loss(lc)
        if v < best_sse:
            best_sse = v
            best_lc = lc
    lo = max(-8.0, best_lc - 0.15)
    hi = min(5.0, best_lc + 0.15)
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(30):
        m1 = hi - phi * (hi - lo)
        m2 = lo + phi * (hi - lo)
        if loss(m1) < loss(m2):
            hi = m2
        else:
            lo = m1
    best_lc = 0.5 * (lo + hi)
    return math.exp(best_lc), math.sqrt(loss(best_lc) / len(cells_data))


def fit_c_hit_mle(hit_data, N: float):
    sqrtN = math.sqrt(N)

    def nll(logc: float) -> float:
        c = math.exp(logc)
        s = 0.0
        for D, k, n in hit_data:
            x = c * D / sqrtN
            p = -math.expm1(-x) if x < 40.0 else 1.0
            p = min(max(p, 1e-12), 1.0 - 1e-12)
            s -= k * math.log(p) + (n - k) * math.log(1.0 - p)
        return s

    best_lc = -2.0
    best_v = float("inf")
    for i in range(131):
        lc = -9.0 + 13.0 * i / 130.0
        v = nll(lc)
        if v < best_v:
            best_v = v
            best_lc = lc
    lo = max(-9.0, best_lc - 0.15)
    hi = min(4.0, best_lc + 0.15)
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(30):
        m1 = hi - phi * (hi - lo)
        m2 = lo + phi * (hi - lo)
        if nll(m1) < nll(m2):
            hi = m2
        else:
            lo = m1
    return math.exp(0.5 * (lo + hi))


def lin_slope(xs, ys):
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den


def main():
    t0 = time.perf_counter()
    data_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "t0870_data.json")
    with open(data_path) as f:
        data = json.load(f)

    rng = random.Random(20260870)
    total_certs = 0
    total_solves = 0
    analyzed = {}
    certified_curves = set()
    N_BOOT = 400

    for run in data["runs"]:
        reg = run["regime"]
        fam = run["family"]
        bits = run["bits"]
        p, a, b, r, N = run["p"], run["a"], run["b"], run["r"], run["N"]
        P = tuple(run["P"])

        ckey = (fam, bits)
        if ckey not in certified_curves:
            assert is_prime(p) and is_prime(r) and r != p
            assert (P[1] * P[1] - (pow(P[0], 3, p) + a * P[0] + b)) % p == 0
            assert ec_mul(r, P, a, p) is None
            if fam == "cm_j0":
                assert p % 3 == 1 and a == 0 and N == (r - 1) // 6 + 1
                beta, lam = run["beta"], run["lam"]
                assert pow(beta, 3, p) == 1 and beta != 1
                assert (lam * lam + lam + 1) % r == 0
                assert ec_mul(lam, P, a, p) == ((beta * P[0]) % p, P[1])
            else:
                assert N == (r - 1) // 2 + 1
            certified_curves.add(ckey)

        cells = run["cells"]
        assert len(cells) == 18
        fit_pts = []
        hit_pts = []
        by_M = {1: [], 4: [], 16: []}
        tot_t2 = tot_t3 = tot_t4 = tot_to = tot_to_tm = tot_ft = tot_fh = 0

        for cell in cells:
            M, rho, D = cell["M"], cell["rho"], cell["D"]
            tots = cell["totals"]
            assert len(tots) >= 10
            assert cell["verified"] == len(tots) * M
            total_solves += cell["verified"]
            for n_rec, qx, qy in cell["certs"]:
                assert ec_mul(n_rec, P, a, p) == (qx, qy)
                total_certs += 1
            gmean = math.exp(sum(math.log(x) for x in tots) / len(tots))
            amean = sum(tots) / len(tots)
            fit_pts.append((float(D), M, gmean))
            hit_pts.append((float(D), cell["first_hits"], cell["first_trials"]))
            by_M[M].append((rho, amean, gmean))
            tot_fh += cell["first_hits"]
            tot_ft += cell["first_trials"]
            tot_t2 += cell["trap2"]
            tot_t3 += cell["trap3"]
            tot_t4 += cell["trap4"]
            tot_to += cell["trap_other"]
            tot_to_tm += cell["timeouts"]

        c_tot, rms_log = fit_c_total_log_ls(fit_pts, float(N))
        c_hit = fit_c_hit_mle(hit_pts, float(N))

        # Bootstrap on c_hit (binomial parametric resampling of exact per-cell trials)
        boot_hit = []
        for _ in range(N_BOOT):
            b_hit = []
            for cell in cells:
                n_tr = cell["first_trials"]
                p_hat = cell["first_hits"] / n_tr
                k_b = sum(1 for _ in range(n_tr) if rng.random() < p_hat)
                b_hit.append((float(cell["D"]), k_b, n_tr))
            boot_hit.append(fit_c_hit_mle(b_hit, float(N)))
        boot_hit_sorted = sorted(boot_hit)

        opt_rho = {}
        for M_val, rows in by_M.items():
            best_row = min(rows, key=lambda r_: r_[1])
            opt_rho[str(M_val)] = best_row[0]

        misses = max(1, tot_ft - tot_fh)
        analyzed[(reg, fam, bits)] = {
            "c_tot": round(c_tot, 4),
            "rms_log": round(rms_log, 3),
            "c_hit": round(c_hit, 4),
            "c_hit_ci": [round(boot_hit_sorted[int(0.025 * N_BOOT)], 4), round(boot_hit_sorted[int(0.975 * N_BOOT)], 4)],
            "boot_hit": boot_hit,
            "opt_rho": opt_rho,
            "first_hit_rate": round(tot_fh / tot_ft, 4),
            "trap_counts": {"t2": tot_t2, "t3": tot_t3, "t4": tot_t4, "other": tot_to, "timeout": tot_to_tm},
            "trap_fracs_of_misses": {
                "t2": round(tot_t2 / misses, 3),
                "t3": round(tot_t3 / misses, 3),
                "t4": round(tot_t4 / misses, 3),
                "other": round(tot_to / misses, 3),
                "timeout": round(tot_to_tm / misses, 3),
            },
        }

    sizes = [24, 26, 28, 32]
    regimes = ["esc0", "esc2", "esc_full"]
    summary = {}

    for reg in regimes:
        print(f"=== REGIME: {reg} ===")
        cg_list, cc_list, rat_list = [], [], []
        boot_slopes_g, boot_slopes_c, boot_slopes_r = [], [], []
        for b in sizes:
            g = analyzed[(reg, "general", b)]
            c = analyzed[(reg, "cm_j0", b)]
            rat = c["c_hit"] / g["c_hit"]
            r_boot = sorted(cb / gb for cb, gb in zip(c["boot_hit"], g["boot_hit"]))
            r_ci = [round(r_boot[int(0.025 * N_BOOT)], 3), round(r_boot[int(0.975 * N_BOOT)], 3)]
            cg_list.append(g["c_hit"])
            cc_list.append(c["c_hit"])
            rat_list.append(round(rat, 3))
            print(
                f"  k={b} | c_hit: gen={g['c_hit']:.4f} {g['c_hit_ci']} | cm={c['c_hit']:.4f} {c['c_hit_ci']} "
                f"| ratio={rat:.3f} {r_ci} | traps(gen)={g['trap_counts']} traps(cm)={c['trap_counts']} "
                f"| opt_rho gen={g['opt_rho']} cm={c['opt_rho']}"
            )

        slope_g = lin_slope(sizes, [math.log2(x) for x in cg_list])
        slope_c = lin_slope(sizes, [math.log2(x) for x in cc_list])
        slope_r = lin_slope(sizes, [math.log2(x) for x in rat_list])

        for bi in range(N_BOOT):
            ys_g = [math.log2(analyzed[(reg, "general", b)]["boot_hit"][bi]) for b in sizes]
            ys_c = [math.log2(analyzed[(reg, "cm_j0", b)]["boot_hit"][bi]) for b in sizes]
            ys_r = [yc - yg for yc, yg in zip(ys_c, ys_g)]
            boot_slopes_g.append(lin_slope(sizes, ys_g))
            boot_slopes_c.append(lin_slope(sizes, ys_c))
            boot_slopes_r.append(lin_slope(sizes, ys_r))
        boot_slopes_g.sort()
        boot_slopes_c.sort()
        boot_slopes_r.sort()
        sg_ci = [round(boot_slopes_g[int(0.025 * N_BOOT)], 4), round(boot_slopes_g[int(0.975 * N_BOOT)], 4)]
        sc_ci = [round(boot_slopes_c[int(0.025 * N_BOOT)], 4), round(boot_slopes_c[int(0.975 * N_BOOT)], 4)]
        sr_ci = [round(boot_slopes_r[int(0.025 * N_BOOT)], 4), round(boot_slopes_r[int(0.975 * N_BOOT)], 4)]
        print(f"  SLOPES (log2/bit): gen={slope_g:+.4f} {sg_ci} | cm={slope_c:+.4f} {sc_ci} | ratio={slope_r:+.4f} {sr_ci}")

        summary[reg] = {
            "c_hit_general": cg_list,
            "c_hit_cm": cc_list,
            "ratio_c_hit": rat_list,
            "slope_gen": round(slope_g, 4),
            "slope_gen_ci": sg_ci,
            "slope_cm": round(slope_c, 4),
            "slope_cm_ci": sc_ci,
            "slope_ratio": round(slope_r, 4),
            "slope_ratio_ci": sr_ci,
        }

    elapsed = time.perf_counter() - t0
    out = {
        "ok": True,
        "curves_certified": len(certified_curves),
        "total_solves_verified_in_campaign": total_solves,
        "stored_certs_reverified": total_certs,
        "esc0_slope_gen": summary["esc0"]["slope_gen"],
        "esc0_slope_cm": summary["esc0"]["slope_cm"],
        "esc0_ratio_c_hit": summary["esc0"]["ratio_c_hit"],
        "esc2_slope_gen": summary["esc2"]["slope_gen"],
        "esc2_slope_cm": summary["esc2"]["slope_cm"],
        "esc2_ratio_c_hit": summary["esc2"]["ratio_c_hit"],
        "esc_full_slope_gen": summary["esc_full"]["slope_gen"],
        "esc_full_slope_cm": summary["esc_full"]["slope_cm"],
        "esc_full_ratio_c_hit": summary["esc_full"]["ratio_c_hit"],
        "elapsed_s": round(elapsed, 2),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()

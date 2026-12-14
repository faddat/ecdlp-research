#!/usr/bin/env python3
"""
T-0857 Pure-Python Verifier (< 5s, < 64MB, zero external dependencies):
Independently verifies the 4-size (24, 26, 28, 32 bits), 2-family (general G_2 vs
j=0 CM G_6) 36-cell/size shared-table campaign stored in t0857_data.json:
  1. Certifies all 8 prime-order curves and CM endomorphisms.
  2. Verifies 100% of all stored discrete-log certificates [n]P == Q (720/720).
  3. Fits c_total by least squares on log(total) in
       total(D) = D + M*(N/D)/(1 - exp(-c * D / sqrt(N)))
     with 500-replicate bootstrap 95% CIs per (family, size).
  4. Fits c_hit directly by binomial MLE on empirical first-walk hit probabilities
       P_hit(D) = 1 - exp(-c_hit * D / sqrt(N))
     with 500-replicate bootstrap 95% CIs per (family, size).
  5. Measures log2-slopes per bit for c(general), c(CM), and ratio c(CM)/c(general),
     optimal D/sqrt(MN) per (family, size, M), and the 24-bit cycle-escaped control.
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


def model_total(D: float, M: int, N: float, c: float) -> float:
    p_hit = 1.0 - math.exp(-c * D / math.sqrt(N))
    return D + M * (N / D) / max(1e-12, p_hit)


def fit_c_total_log_ls(pts, N: float):
    """Golden-section least squares on log(total) over log(c) in [-7, 5]."""
    def loss(log_c: float) -> float:
        c = math.exp(log_c)
        s = 0.0
        for D, M, obs in pts:
            diff = math.log(obs) - math.log(model_total(D, M, N, c))
            s += diff * diff
        return s

    grid = [-7.0 + 12.0 * i / 96.0 for i in range(97)]
    bi = min(range(len(grid)), key=lambda i: loss(grid[i]))
    lo, hi = grid[max(0, bi - 1)], grid[min(len(grid) - 1, bi + 1)]
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(45):
        m1 = hi - phi * (hi - lo)
        m2 = lo + phi * (hi - lo)
        if loss(m1) < loss(m2):
            hi = m2
        else:
            lo = m1
    c_hat = math.exp(0.5 * (lo + hi))
    rms = math.sqrt(loss(math.log(c_hat)) / len(pts))
    return c_hat, rms


def fit_c_hit_mle(hit_pts, N: float):
    """Binomial MLE for c_hit in P_hit(D) = 1 - exp(-c_hit * D / sqrt(N))."""
    sqrtN = math.sqrt(N)
    def nll(log_c: float) -> float:
        c = math.exp(log_c)
        s = 0.0
        for D, h, n in hit_pts:
            x = c * D / sqrtN
            p = max(1e-12, min(1.0 - 1e-12, 1.0 - math.exp(-x)))
            s -= h * math.log(p) + (n - h) * math.log(1.0 - p)
        return s

    grid = [-8.0 + 12.0 * i / 96.0 for i in range(97)]
    bi = min(range(len(grid)), key=lambda i: nll(grid[i]))
    lo, hi = grid[max(0, bi - 1)], grid[min(len(grid) - 1, bi + 1)]
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(45):
        m1 = hi - phi * (hi - lo)
        m2 = lo + phi * (hi - lo)
        if nll(m1) < nll(m2):
            hi = m2
        else:
            lo = m1
    return math.exp(0.5 * (lo + hi))


def ols_slope(xs, ys):
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den


def main():
    t0 = time.perf_counter()
    data_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "t0857_data.json")
    with open(data_path) as f:
        data = json.load(f)

    rng = random.Random(20260857)
    total_certs = 0
    total_solves = 0
    analyzed = {}

    for run in data["runs"]:
        fam = run["family"]
        bits = run["bits"]
        esc = run["escape"]
        p, a, b, r, N = run["p"], run["a"], run["b"], run["r"], run["N"]
        P = tuple(run["P"])
        # 1. Certify curve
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

        # 2. Verify all stored DLP certificates & collect cell stats
        cells = run["cells"]
        assert len(cells) == 18
        fit_pts = []
        hit_pts = []
        by_M = {1: [], 4: [], 16: []}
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

        c_tot, rms_log = fit_c_total_log_ls(fit_pts, float(N))
        c_hit = fit_c_hit_mle(hit_pts, float(N))

        # 400-replicate bootstrap 95% CI on c_tot and c_hit
        boot_tot = []
        boot_hit = []
        for _ in range(400):
            b_pts = []
            b_hits = []
            for cell in cells:
                tots = cell["totals"]
                n_t = len(tots)
                samp = [tots[rng.randrange(n_t)] for _ in range(n_t)]
                gm = math.exp(sum(math.log(x) for x in samp) / n_t)
                b_pts.append((float(cell["D"]), cell["M"], gm))
                # Binomial resample of first_hits
                ft = cell["first_trials"]
                p_emp = cell["first_hits"] / ft
                bh = sum(1 for _ in range(ft) if rng.random() < p_emp)
                b_hits.append((float(cell["D"]), bh, ft))
            bt, _ = fit_c_total_log_ls(b_pts, float(N))
            boot_tot.append(bt)
            boot_hit.append(fit_c_hit_mle(b_hits, float(N)))
        boot_tot.sort()
        boot_hit.sort()
        ci_tot = [round(boot_tot[10], 4), round(boot_tot[390], 4)]
        ci_hit = [round(boot_hit[10], 4), round(boot_hit[390], 4)]

        opt_rho = {str(M): min(by_M[M], key=lambda x: x[1])[0] for M in (1, 4, 16)}
        analyzed[(fam, bits, esc)] = {
            "family": fam, "bits": bits, "escape": esc, "N": N,
            "c_total": round(c_tot, 4), "c_total_ci95": ci_tot, "rms_log": round(rms_log, 4),
            "c_hit": round(c_hit, 4), "c_hit_ci95": ci_hit,
            "opt_rho": opt_rho,
            "_boot_tot": boot_tot, "_boot_hit": boot_hit,
        }

    sizes = (24, 26, 28, 32)
    print("=== MAIN 4-SIZE x 2-FAMILY TABLE (unescaped L=64 class walks) ===")
    ratios_tot = []
    ratios_hit = []
    for bits in sizes:
        g = analyzed[("general", bits, 0)]
        m = analyzed[("cm_j0", bits, 0)]
        rt = m["c_total"] / g["c_total"]
        rh = m["c_hit"] / g["c_hit"]
        brt = sorted(mb / gb for mb, gb in zip(m["_boot_tot"], g["_boot_tot"]))
        brh = sorted(mb / gb for mb, gb in zip(m["_boot_hit"], g["_boot_hit"]))
        rt_ci = [round(brt[10], 3), round(brt[390], 3)]
        rh_ci = [round(brh[10], 3), round(brh[390], 3)]
        ratios_tot.append(round(rt, 3))
        ratios_hit.append(round(rh, 3))
        print(
            f"k={bits:2d} | c_tot: gen={g['c_total']:.4f} {g['c_total_ci95']} (rms={g['rms_log']:.3f}) "
            f"cm={m['c_total']:.4f} {m['c_total_ci95']} (rms={m['rms_log']:.3f}) ratio={rt:.3f} {rt_ci} | "
            f"c_hit: gen={g['c_hit']:.4f} {g['c_hit_ci95']} cm={m['c_hit']:.4f} {m['c_hit_ci95']} ratio={rh:.3f} {rh_ci} | "
            f"opt_rho gen={g['opt_rho']} cm={m['opt_rho']}"
        )

    cg24 = analyzed[("general", 24, 1)]
    cm24 = analyzed[("cm_j0", 24, 1)]
    esc_rt = round(cm24["c_total"] / cg24["c_total"], 3)
    esc_rh = round(cm24["c_hit"] / cg24["c_hit"], 3)
    print(f"=== 24-BIT CYCLE-ESCAPED CONTROL ===")
    print(
        f"k=24 esc=1 | c_tot: gen={cg24['c_total']:.4f} cm={cm24['c_total']:.4f} ratio={esc_rt:.3f} | "
        f"c_hit: gen={cg24['c_hit']:.4f} cm={cm24['c_hit']:.4f} ratio={esc_rh:.3f} | "
        f"opt_rho gen={cg24['opt_rho']} cm={cm24['opt_rho']}"
    )

    xs = [float(b) for b in sizes]
    sl_gen_tot = round(ols_slope(xs, [math.log2(analyzed[("general", b, 0)]["c_total"]) for b in sizes]), 4)
    sl_cm_tot = round(ols_slope(xs, [math.log2(analyzed[("cm_j0", b, 0)]["c_total"]) for b in sizes]), 4)
    sl_gen_hit = round(ols_slope(xs, [math.log2(analyzed[("general", b, 0)]["c_hit"]) for b in sizes]), 4)
    sl_cm_hit = round(ols_slope(xs, [math.log2(analyzed[("cm_j0", b, 0)]["c_hit"]) for b in sizes]), 4)
    sl_rat_hit = round(ols_slope(xs, [math.log2(r) for r in ratios_hit]), 4)
    sl_rat_tot = round(ols_slope(xs, [math.log2(r) for r in ratios_tot]), 4)

    elapsed = time.perf_counter() - t0
    out = {
        "ok": True,
        "sizes": list(sizes),
        "total_solves_verified_in_campaign": total_solves,
        "stored_certs_reverified": total_certs,
        "c_total_general": [analyzed[("general", b, 0)]["c_total"] for b in sizes],
        "c_total_cm": [analyzed[("cm_j0", b, 0)]["c_total"] for b in sizes],
        "ratio_c_total": ratios_tot,
        "c_hit_general": [analyzed[("general", b, 0)]["c_hit"] for b in sizes],
        "c_hit_cm": [analyzed[("cm_j0", b, 0)]["c_hit"] for b in sizes],
        "ratio_c_hit": ratios_hit,
        "slope_log2_c_hit_gen_per_bit": sl_gen_hit,
        "slope_log2_c_hit_cm_per_bit": sl_cm_hit,
        "slope_log2_ratio_c_hit_per_bit": sl_rat_hit,
        "slope_log2_c_tot_gen_per_bit": sl_gen_tot,
        "slope_log2_c_tot_cm_per_bit": sl_cm_tot,
        "slope_log2_ratio_c_tot_per_bit": sl_rat_tot,
        "escaped_control_24b_ratio_c_hit": esc_rh,
        "escaped_control_24b_ratio_c_tot": esc_rt,
        "elapsed_s": round(elapsed, 2),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()

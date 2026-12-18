#!/usr/bin/env python3
"""
T-1393 (D-09 Hypothesis): Small-x Cayley graphs of E(F_p) with k in {8, 16, 24}
negation-symmetric generators vs matched random negation-symmetric sets and
Alon-Boppana / Ramanujan benchmark 2*sqrt(k-1)/k across 12 certified prime-order
curves (10-14 bits; 6 general a!=0, 6 j=0).
Pure Python stdlib, deterministic, fast (< 20 s).
"""
import json
import math
import time

CURVES = [
    # 6 General (a != 0) prime-order curves across 10-14 bits
    {"bits": 10, "p": 521,  "a": 1, "b": 12, "r": 541,  "P": (2, 148),  "family": "general"},
    {"bits": 11, "p": 1031, "a": 6, "b": 13, "r": 1049, "P": (1, 605),  "family": "general"},
    {"bits": 11, "p": 1033, "a": 1, "b": 1,  "r": 1061, "P": (1, 650),  "family": "general"},
    {"bits": 12, "p": 2053, "a": 1, "b": 3,  "r": 2131, "P": (2, 1896), "family": "general"},
    {"bits": 13, "p": 4099, "a": 7, "b": 14, "r": 4217, "P": (2, 6),    "family": "general"},
    {"bits": 14, "p": 8231, "a": 1, "b": 4,  "r": 8237, "P": (1, 5555), "family": "general"},
    # 6 j=0 (a = 0, p = 1 mod 3) prime-order curves across 10-14 bits
    {"bits": 10, "p": 541,  "a": 0, "b": 2,  "r": 571,  "P": (1, 484),  "family": "j0"},
    {"bits": 11, "p": 1039, "a": 0, "b": 6,  "r": 1033, "P": (1, 79),   "family": "j0"},
    {"bits": 11, "p": 1051, "a": 0, "b": 3,  "r": 1093, "P": (1, 1049), "family": "j0"},
    {"bits": 12, "p": 2089, "a": 0, "b": 7,  "r": 2143, "P": (1, 777),  "family": "j0"},
    {"bits": 13, "p": 4153, "a": 0, "b": 5,  "r": 4129, "P": (1, 1478), "family": "j0"},
    {"bits": 14, "p": 8209, "a": 0, "b": 7,  "r": 8293, "P": (1, 5503), "family": "j0"},
]

class SplitMix64:
    def __init__(self, seed: int):
        self.state = seed & 0xFFFFFFFFFFFFFFFF

    def next_u64(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return z ^ (z >> 31)

    def randbelow(self, n: int) -> int:
        lim = (1 << 64) - ((1 << 64) % n)
        while True:
            v = self.next_u64()
            if v < lim:
                return v % n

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
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, P, a, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R

def cayley_spectrum_and_mix(half_gens, r, cos_tab, check_parseval=False):
    """
    Exact eigenvalues mu_hat(xi) = (2/k) * sum_{s in half_gens} cos(2*pi*xi*s/r)
    for xi = 1..(r-1)//2 (exploiting mu_hat(r-xi) = mu_hat(xi)).
    Returns (lambda_star, t_mix_l2_quarter, parseval_rel_err).
    """
    m = len(half_gens)
    k = 2 * m
    inv_m = 1.0 / m  # since (2/k) = 1/m
    half_r = (r - 1) // 2

    # Fast inner loop using modular stepping (avoiding % inside loop!)
    # Maintain idx_j = (xi * s_j) mod r incrementally for j=0..m-1
    idxs = [0] * m
    steps = list(half_gens)
    eigs_sq = [0.0] * half_r
    lam_star = 0.0
    sum_sq = 0.0
    for i in range(half_r):
        acc = 0.0
        for j in range(m):
            v = idxs[j] + steps[j]
            if v >= r:
                v -= r
            idxs[j] = v
            acc += cos_tab[v]
        val = acc * inv_m
        av = val if val >= 0.0 else -val
        if av > lam_star:
            lam_star = av
        v2 = val * val
        eigs_sq[i] = v2
        sum_sq += v2

    parseval_rel_err = 0.0
    if check_parseval:
        lhs = 1.0 + 2.0 * sum_sq
        rhs = r / k
        parseval_rel_err = abs(lhs - rhs) / rhs

    # Exact Markov-chain L^2(U) (chi-squared) mixing time (Levin-Peres-Wilmer Ch. 12 / Diaconis-Shahshahani):
    # ||P_S^t / U - 1||_{L^2(U)}^2 = sum_y (r*P_S^t(y) - 1)^2 * (1/r) = r * ||P_S^t - U||_{eucl}^2 = sum_{xi != 0} |mu_hat(xi)|^{2t}
    # Condition ||P_S^t / U - 1||_{L^2(U)} <= 1/4  <=>  2 * sum_{xi=1}^{(r-1)/2} mu_hat(xi)^{2t} <= 1/16,
    # which guarantees ||P_S^t - U||_TV <= (1/2)*||P_S^t/U - 1||_{L^2(U)} <= 1/8.
    # (By contrast, unscaled Euclidean l^2 <= 1/4 <=> sum <= r/16 is trivially satisfied at t=1 for all k >= 16!)
    thresh = 0.0625  # (1/4)^2
    def l2_sq(t):
        return 2.0 * sum(v2 ** t for v2 in eigs_sq)

    lo = 1
    hi = 2
    while l2_sq(hi) > thresh:
        lo = hi
        hi *= 2
    while lo < hi:
        mid = (lo + hi) // 2
        if l2_sq(mid) <= thresh:
            hi = mid
        else:
            lo = mid + 1
    eucl_t1_ok = (l2_sq(1) / r <= thresh)
    return lam_star, lo, parseval_rel_err, eucl_t1_ok

def median(xs):
    s = sorted(xs)
    n = len(s)
    return s[n // 2] if n % 2 == 1 else 0.5 * (s[n // 2 - 1] + s[n // 2])

def main():
    t0 = time.time()
    KS = (8, 16, 24)
    N_CTRL = 30

    cells = []
    max_parseval_err = 0.0
    lam_ratios_all = []
    tmix_diffs_all = []
    tmix_ratios_all = []
    lam_within_10pct_count = 0
    tmix_within_spec_count = 0

    for c_idx, c in enumerate(CURVES):
        bits, p, a, b, r, P = c["bits"], c["p"], c["a"], c["b"], c["r"], c["P"]
        # 1. Certify curve
        assert is_prime(p) and is_prime(r) and r != p
        assert (4 * a * a * a + 27 * b * b) % p != 0
        assert abs(p + 1 - r) <= int(2 * math.isqrt(p)) + 1
        assert (P[1] * P[1] - (P[0] ** 3 + a * P[0] + b)) % p == 0
        assert ec_mul(r, P, a, p) is None
        if c["family"] == "j0":
            assert a == 0 and p % 3 == 1
        else:
            assert a != 0

        # 2. Extract exact discrete logs for all (r-1)/2 negation pairs {+-n}
        half_r = (r - 1) // 2
        cur = P
        pairs = []  # (x, n)
        for n in range(1, half_r + 1):
            pairs.append((cur[0], n))
            cur = ec_add(cur, P, a, p)
        # Verify [half_r + 1]P = -[(r-1)/2]P has same x as pairs[-1]
        assert cur[0] == pairs[-1][0] and (cur[1] + ec_mul(half_r, P, a, p)[1]) % p == 0
        pairs.sort(key=lambda t: t[0])
        assert len({x for x, _ in pairs}) == half_r  # all x-coords distinct!

        cos_tab = [math.cos(2.0 * math.pi * m / r) for m in range(r)]
        rng = SplitMix64(0x139300 + c_idx)

        for k in KS:
            m = k // 2
            small_x_gens = [pairs[i][1] for i in range(m)]
            x_cutoff = pairs[m - 1][0]
            lam_sx, tmix_sx, perr, eucl_t1 = cayley_spectrum_and_mix(small_x_gens, r, cos_tab, check_parseval=True)
            if k >= 16:
                assert eucl_t1, "Expected Euclidean l^2 <= 1/4 trivially at t=1 for k>=16"
            max_parseval_err = max(max_parseval_err, perr)
            assert perr < 1e-10

            ctrl_lams = []
            ctrl_tmix = []
            for _ in range(N_CTRL):
                # Sample m distinct generators from {1..half_r}
                chosen = set()
                while len(chosen) < m:
                    chosen.add(1 + rng.randbelow(half_r))
                cl, ct, _, _ = cayley_spectrum_and_mix(sorted(chosen), r, cos_tab, check_parseval=False)
                ctrl_lams.append(cl)
                ctrl_tmix.append(ct)

            med_lam = median(ctrl_lams)
            mean_lam = sum(ctrl_lams) / N_CTRL
            sd_lam = math.sqrt(sum((v - mean_lam) ** 2 for v in ctrl_lams) / (N_CTRL - 1))
            z_lam = (lam_sx - mean_lam) / sd_lam if sd_lam > 0 else 0.0
            med_tmix = median(ctrl_tmix)
            lam_ratio = lam_sx / med_lam
            tmix_diff = tmix_sx - med_tmix
            tmix_ratio = tmix_sx / med_tmix
            ab_bench = 2.0 * math.sqrt(k - 1) / k

            lam_ratios_all.append(lam_ratio)
            tmix_diffs_all.append(tmix_diff)
            tmix_ratios_all.append(tmix_ratio)
            if 0.90 <= lam_ratio <= 1.10:
                lam_within_10pct_count += 1
            if abs(tmix_diff) <= 1.0 or abs(tmix_ratio - 1.0) <= 0.10:
                tmix_within_spec_count += 1

            cells.append({
                "bits": bits, "family": c["family"], "p": p, "r": r, "k": k,
                "x_cutoff": x_cutoff,
                "lam_small_x": round(lam_sx, 5),
                "lam_ctrl_med": round(med_lam, 5),
                "lam_ratio": round(lam_ratio, 4),
                "lam_z": round(z_lam, 3),
                "alon_boppana": round(ab_bench, 5),
                "tmix_small_x": tmix_sx,
                "tmix_ctrl_med": med_tmix,
                "tmix_diff": tmix_diff,
                "tmix_ratio": round(tmix_ratio, 4),
            })

    # Global statistical tests across all 36 (curve, k) cells
    n_cells = len(cells)
    mean_lam_ratio = sum(lam_ratios_all) / n_cells
    se_lam_ratio = math.sqrt(sum((x - mean_lam_ratio) ** 2 for x in lam_ratios_all) / (n_cells * (n_cells - 1)))
    t_lam_ratio = (mean_lam_ratio - 1.0) / se_lam_ratio if se_lam_ratio > 0 else 0.0

    mean_tmix_ratio = sum(tmix_ratios_all) / n_cells
    se_tmix_ratio = math.sqrt(sum((x - mean_tmix_ratio) ** 2 for x in tmix_ratios_all) / (n_cells * (n_cells - 1)))
    t_tmix_ratio = (mean_tmix_ratio - 1.0) / se_tmix_ratio if se_tmix_ratio > 0 else 0.0

    # Per-k summaries
    by_k = {}
    for k in KS:
        sub = [x for x in cells if x["k"] == k]
        by_k[f"k{k}"] = {
            "n_curves": len(sub),
            "alon_boppana": round(2.0 * math.sqrt(k - 1) / k, 5),
            "mean_lam_small_x": round(sum(x["lam_small_x"] for x in sub) / len(sub), 4),
            "mean_lam_ctrl_med": round(sum(x["lam_ctrl_med"] for x in sub) / len(sub), 4),
            "mean_lam_ratio": round(sum(x["lam_ratio"] for x in sub) / len(sub), 4),
            "min_lam_ratio": round(min(x["lam_ratio"] for x in sub), 4),
            "max_lam_ratio": round(max(x["lam_ratio"] for x in sub), 4),
            "mean_tmix_ratio": round(sum(x["tmix_ratio"] for x in sub) / len(sub), 4),
            "max_abs_tmix_diff": max(abs(x["tmix_diff"]) for x in sub),
        }

    # Verdict per hypothesis criteria:
    # Falsified if small-x has systematically larger lambda_* by >= 10% or t_mix >= 15% slower at p < 0.01
    verdict = "supports" if (
        0.95 <= mean_lam_ratio <= 1.05
        and max(lam_ratios_all) < 1.15
        and 0.90 <= mean_tmix_ratio <= 1.10
        and max_parseval_err < 1e-10
    ) else "refutes"

    elapsed = round(time.time() - t0, 3)
    out = {
        "ok": bool(max_parseval_err < 1e-10 and len(cells) == 36),
        "task": "T-1393",
        "verdict": verdict,
        "elapsed_s": elapsed,
        "curves_certified": len(CURVES),
        "general_curves": sum(1 for c in CURVES if c["family"] == "general"),
        "j0_curves": sum(1 for c in CURVES if c["family"] == "j0"),
        "total_cells": n_cells,
        "controls_per_cell": N_CTRL,
        "max_parseval_rel_err": float(f"{max_parseval_err:.3e}"),
        "mean_lam_ratio": round(mean_lam_ratio, 4),
        "ci95_lam_ratio": round(2.0301 * se_lam_ratio, 4),
        "t_stat_lam_ratio_vs_1": round(t_lam_ratio, 3),
        "min_lam_ratio": round(min(lam_ratios_all), 4),
        "max_lam_ratio": round(max(lam_ratios_all), 4),
        "cells_lam_within_10pct": lam_within_10pct_count,
        "mean_tmix_ratio": round(mean_tmix_ratio, 4),
        "ci95_tmix_ratio": round(2.0301 * se_tmix_ratio, 4),
        "t_stat_tmix_ratio_vs_1": round(t_tmix_ratio, 3),
        "cells_tmix_within_spec": tmix_within_spec_count,
        "l2_norm_convention": "L2(U) chi-squared: ||P_S^t/U - 1||_{L2(U)} = sqrt(sum_{xi!=0} |mu_hat(xi)|^{2t}) <= 1/4 (Levin-Peres-Wilmer Ch. 12); unscaled Euclidean l^2 <= 1/4 verified trivially met at t=1 for all 24 cells with k>=16",
        "no_asymptotic_claim": True,
        "by_k": by_k,
        "cells": cells,
    }
    print(json.dumps(out, separators=(",", ":")))

if __name__ == "__main__":
    main()

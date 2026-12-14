#!/usr/bin/env python3
"""
Task T-0798: Hit Probability vs Jump Magnitude (Small [1]P..[32]P vs Large Random Jumps)
for Both Negation and G6 Class Maps on the 22-Bit Prime-Order j = 0 CM Curve.

Tests whether the small-jump walk-length anomaly discovered in S-01121/S-01124 (where small
monotone jumps [1]P..[32]P lengthen the negation-class walk dramatically while leaving G6
near ~1.5*sqrt(N)) shifts the shared-table hit constant c in P_hit(alpha) = 1 - exp(-c * alpha).

Two controlled table-construction arms isolate BOTH mechanisms:
  - Arm A (same_regime_table): Shared table of D = round(alpha * sqrt(N)) distinct classes
    built by restarted walks using the SAME jump regime (realistic single-regime campaign).
  - Arm B (uniform_table): Shared table of D distinct classes sampled uniformly at random
    in E(F_p) (purely isolating the target walk's distinct-class coverage from table clumping).
  - Plus a low-alpha calibration on Arm B negation_small (alpha in {0.01, 0.02, 0.05, 0.10})
    so its huge effective c is resolved with a tight finite profile-likelihood CI without
    100%-hit saturation.

Setup:
  - Certified 22-bit prime-order j = 0 CM curve (matching S-01089 / T-0794):
      E : y^2 = x^3 + 2 over F_p, p = 4,194,301 (= 1 mod 3),
      prime order r = 4,193,929 (= 1 mod 6, h = 1),
      verified explicitly by [r]P == O and [lam]P == (w*x_P, y_P).
      N_G6 = (r - 1)/6 + 1 = 698,989 (sqrt(N_G6) = 836.06),
      N_neg = (r - 1)/2 + 1 = 2,096,965 (sqrt(N_neg) = 1,448.09).
  - Exact pure additive class-keyed walk W_{t+1} = W_t + [s_{hash(key(W_t))}]P (with safe
    2-torsion guard y1 == 0 -> None in ec_add_j0).
  - Two jump regimes (L = 32):
      * small: deterministic small jump set {[1]P, [2]P, ..., [32]P}
      * large: 32 independent large random jumps {[s_i]P}, s_i uniform in [1, r - 1]
  - Two class maps on the exact same curve:
      * g6: key = x^3 mod p, 6-candidate recovery (c * a_tab - u) mod r
      * negation: key = x, 2-candidate recovery (a_tab - u, -a_tab - u) mod r
  - Four D/sqrt(N) values: alpha in {0.25, 0.5, 1.0, 2.0}, 60 walks per cell per arm
    (960 walks in Arm A + 960 walks in Arm B + 240 low-alpha Arm B walks + 240 free walks).
  - Every single hit is recovered explicitly and verified by [k]P == Q.

Pure Python stdlib only, deterministic (seed 20261214), fast (< 45 s), low RAM (< 100 MB).
"""

import json
import math
import random
import resource
import statistics
import sys
import time

SEED = 20261214
P_FIELD = 4194301
B_CURVE = 2
R_ORDER = 4193929

L_JUMPS = 32
ALPHAS = (0.25, 0.5, 1.0, 2.0)
LOW_ALPHAS = (0.01, 0.02, 0.05, 0.10)
WALKS_PER_CELL = 60
FREE_WALKS = 60
CHI2_95 = 3.841458820694124


def tonelli_shanks(n: int, p: int):
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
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


def ec_add_j0(P, Q, p: int):
    """Exact affine addition/doubling on y^2 = x^3 + b over F_p with 2-torsion guard."""
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if y1 == 0 or (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul_j0(k: int, P, p: int):
    if k == 0 or P is None:
        return None
    if k < 0:
        P = (P[0], (-P[1]) % p)
        k = -k
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add_j0(R, Q, p)
        Q = ec_add_j0(Q, Q, p)
        k >>= 1
    return R


def build_pow2_table(P, p: int, bits: int = 23):
    tbl = [P]
    cur = P
    for _ in range(bits - 1):
        cur = ec_add_j0(cur, cur, p)
        tbl.append(cur)
    return tbl


def ec_mul_fast(k: int, pow2_P: list, p: int):
    if k == 0:
        return None
    R = None
    bit = 0
    while k > 0:
        if k & 1:
            R = ec_add_j0(R, pow2_P[bit], p)
        k >>= 1
        bit += 1
    return R


def find_cube_root_of_unity(mod: int) -> int:
    for g in range(2, 200):
        w = pow(g, (mod - 1) // 3, mod)
        if w != 1 and (w * w + w + 1) % mod == 0:
            return w
    raise RuntimeError("No cube root of unity")


def loglik(c: float, data: list) -> float:
    if c <= 0.0:
        return -1e300
    ll = 0.0
    for alpha, hits, total in data:
        x = c * alpha
        if x < 1e-12:
            lp = math.log(x)
        elif x > 50.0:
            lp = -math.exp(-x)
        else:
            lp = math.log(-math.expm1(-x))
        lq = -x
        if hits > 0:
            ll += hits * lp
        if total - hits > 0:
            ll += (total - hits) * lq
    return ll


def fit_mle_and_profile_ci(data: list):
    # Expand search bracket up to 100.0 so high-c small-jump regimes are never clipped
    lo, hi = 1e-4, 100.0
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c1 = hi - gr * (hi - lo)
    c2 = lo + gr * (hi - lo)
    f1, f2 = loglik(c1, data), loglik(c2, data)
    for _ in range(100):
        if f1 < f2:
            lo = c1
            c1, f1 = c2, f2
            c2 = lo + gr * (hi - lo)
            f2 = loglik(c2, data)
        else:
            hi = c2
            c2, f2 = c1, f1
            c1 = hi - gr * (hi - lo)
            f1 = loglik(c1, data)
    c_hat = 0.5 * (lo + hi)
    ll_max = loglik(c_hat, data)
    thresh = ll_max - 0.5 * CHI2_95

    a, b = 1e-6, c_hat
    if loglik(a, data) >= thresh:
        ci_lo = 0.0
    else:
        for _ in range(80):
            mid = 0.5 * (a + b)
            if loglik(mid, data) < thresh:
                a = mid
            else:
                b = mid
        ci_lo = 0.5 * (a + b)

    a, b = c_hat, 200.0
    if loglik(b, data) >= thresh:
        ci_hi = float("inf")
    else:
        for _ in range(80):
            mid = 0.5 * (a + b)
            if loglik(mid, data) >= thresh:
                a = mid
            else:
                b = mid
        ci_hi = 0.5 * (a + b)

    rmse = math.sqrt(sum((h / n - (-math.expm1(-c_hat * al))) ** 2 for al, h, n in data) / len(data))
    return c_hat, ci_lo, ci_hi, rmse


def make_jumps(regime: str, rng: random.Random, p: int, r: int, P):
    step_s = []
    step_x = []
    step_y = []
    if regime == "small":
        cur = None
        for s in range(1, L_JUMPS + 1):
            cur = ec_add_j0(cur, P, p)
            step_s.append(s)
            step_x.append(cur[0])
            step_y.append(cur[1])
    elif regime == "large":
        for _ in range(L_JUMPS):
            s = rng.randrange(1, r)
            R = ec_mul_j0(s, P, p)
            step_s.append(s)
            step_x.append(R[0])
            step_y.append(R[1])
    else:
        raise ValueError(regime)
    return step_s, step_x, step_y


def measure_free_walk_lengths(map_name: str, regime: str, base_seed: int,
                              p: int, r: int, P, N: int):
    """Measure exact free-walk distinct classes visited before first class-key repeat (60 walks)."""
    is_g6 = (map_name == "g6")
    rng = random.Random(base_seed)
    step_s, step_x, step_y = make_jumps(regime, rng, p, r, P)
    salt = rng.getrandbits(64)
    L = L_JUMPS
    sqrt_N = math.sqrt(N)
    # Generous safety cap (250,000 >> r / 33 ~ 127,000) so walks terminate naturally by repeat
    max_cap = 250000
    lens = []
    cap_hits = 0

    for _ in range(FREE_WALKS):
        a0 = rng.randrange(1, r)
        W = ec_mul_j0(a0, P, p)
        wx, wy = W
        seen = set()
        steps = 0
        while True:
            key = (wx * wx % p) * wx % p if is_g6 else wx
            if key in seen:
                break
            if steps >= max_cap:
                cap_hits += 1
                break
            seen.add(key)
            h = ((key ^ salt) * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
            idx = (h ^ (h >> 32)) % L
            rx, ry = step_x[idx], step_y[idx]
            if wx == rx:
                if wy == 0 or (wy + ry) % p == 0:
                    break
                slope = (3 * wx * wx * pow(2 * wy, -1, p)) % p
            else:
                slope = ((ry - wy) * pow(rx - wx, -1, p)) % p
            nx = (slope * slope - wx - rx) % p
            wy = (slope * (wx - nx) - wy) % p
            wx = nx
            steps += 1
        lens.append(steps)

    return {
        "walks": FREE_WALKS,
        "mean_steps": round(statistics.mean(lens), 1),
        "median_steps": round(statistics.median(lens), 1),
        "mean_over_sqrtN": round(statistics.mean(lens) / sqrt_N, 4),
        "median_over_sqrtN": round(statistics.median(lens) / sqrt_N, 4),
        "cap_hits": cap_hits,
    }


def measure_hit_law(map_name: str, regime: str, base_seed: int,
                    p: int, r: int, P, pow2_P: list, N: int, g6_mults: tuple,
                    table_mode: str = "same_regime", alphas: tuple = ALPHAS):
    """
    Measure P_hit(alpha) for alpha in `alphas` (60 walks per cell) under `map_name` and `regime`.
    Uses 10 independent (step_map, table) pairs x 6 targets = 60 walks per cell (zero shared
    prefixes across cells).
      - table_mode == "same_regime": shared table of D distinct classes built by restarted walks
        using the SAME jump regime (realistic single-regime campaign).
      - table_mode == "uniform": shared table of D distinct classes sampled uniformly at random
        from E(F_p) (isolates target walk coverage from spatial table clumping).
    Every hit is recovered via the exact 2-candidate (negation) or 6-candidate (G6) relation and
    verified by [k]P == Q.
    """
    is_g6 = (map_name == "g6")
    sqrt_N = math.sqrt(N)
    L = L_JUMPS
    n_tables = 10
    targets_per_table = WALKS_PER_CELL // n_tables  # 6
    assert n_tables * targets_per_table == WALKS_PER_CELL

    cell_out = {}
    mle_data = []
    total_hits = 0
    total_verified = 0
    total_walks = 0
    # Safety cap for uncapped natural termination (> r / 33 ~ 127k)
    walk_cap = 250000

    for a_idx, alpha in enumerate(alphas):
        D = max(1, round(alpha * sqrt_N))
        hits = 0
        verified = 0
        walk_lens = []
        hit_lens = []
        miss_lens = []

        for tbl_idx in range(n_tables):
            rng = random.Random(base_seed + 10000 * a_idx + 100 * tbl_idx)
            step_s, step_x, step_y = make_jumps(regime, rng, p, r, P)
            salt = rng.getrandbits(64)

            table = {}
            if table_mode == "uniform":
                while len(table) < D:
                    a_cur = rng.randrange(1, r)
                    W = ec_mul_fast(a_cur, pow2_P, p)
                    if W is None:
                        continue
                    wx, wy = W
                    key = (wx * wx % p) * wx % p if is_g6 else wx
                    if key not in table:
                        table[key] = a_cur
            elif table_mode == "same_regime":
                # Build shared table of D distinct classes via restarted walks of the SAME regime
                seg_cap = max(32, round(sqrt_N))
                while len(table) < D:
                    a_cur = rng.randrange(1, r)
                    W = ec_mul_fast(a_cur, pow2_P, p)
                    if W is None:
                        continue
                    wx, wy = W
                    key = (wx * wx % p) * wx % p if is_g6 else wx
                    if key in table:
                        continue
                    table[key] = a_cur
                    seg = 0
                    while len(table) < D and seg < seg_cap:
                        h = ((key ^ salt) * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
                        idx = (h ^ (h >> 32)) % L
                        rx, ry = step_x[idx], step_y[idx]
                        s_i = step_s[idx]
                        if wx == rx:
                            if wy == 0 or (wy + ry) % p == 0:
                                break
                            slope = (3 * wx * wx * pow(2 * wy, -1, p)) % p
                        else:
                            slope = ((ry - wy) * pow(rx - wx, -1, p)) % p
                        nx = (slope * slope - wx - rx) % p
                        wy = (slope * (wx - nx) - wy) % p
                        wx = nx
                        a_cur = (a_cur + s_i) % r
                        seg += 1
                        key = (wx * wx % p) * wx % p if is_g6 else wx
                        if key in table:
                            break
                        table[key] = a_cur
            else:
                raise ValueError(table_mode)

            assert len(table) == D

            # Run 6 independent random targets per table (single walk: stop on table hit or self-repeat)
            for _ in range(targets_per_table):
                k_true = rng.randrange(1, r)
                Q = ec_mul_fast(k_true, pow2_P, p)
                u_cur = rng.randrange(1, r)
                W = ec_add_j0(ec_mul_fast(u_cur, pow2_P, p), Q, p)
                while W is None:
                    u_cur = rng.randrange(1, r)
                    W = ec_add_j0(ec_mul_fast(u_cur, pow2_P, p), Q, p)
                wx, wy = W
                seen = set()
                steps = 0
                hit_flag = False

                while True:
                    key = (wx * wx % p) * wx % p if is_g6 else wx
                    if key in table:
                        a_tab = table[key]
                        solved_k = None
                        if is_g6:
                            for mult in g6_mults:
                                cand = (mult * a_tab - u_cur) % r
                                if ec_mul_fast(cand, pow2_P, p) == Q:
                                    solved_k = cand
                                    break
                        else:
                            for cand in ((a_tab - u_cur) % r, (-a_tab - u_cur) % r):
                                if ec_mul_fast(cand, pow2_P, p) == Q:
                                    solved_k = cand
                                    break
                        assert solved_k is not None and solved_k == k_true and ec_mul_j0(solved_k, P, p) == Q
                        hit_flag = True
                        hits += 1
                        verified += 1
                        break

                    if key in seen or steps >= walk_cap:
                        break
                    seen.add(key)

                    h = ((key ^ salt) * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
                    idx = (h ^ (h >> 32)) % L
                    rx, ry = step_x[idx], step_y[idx]
                    s_i = step_s[idx]
                    if wx == rx:
                        if wy == 0 or (wy + ry) % p == 0:
                            break
                        slope = (3 * wx * wx * pow(2 * wy, -1, p)) % p
                    else:
                        slope = ((ry - wy) * pow(rx - wx, -1, p)) % p
                    nx = (slope * slope - wx - rx) % p
                    wy = (slope * (wx - nx) - wy) % p
                    wx = nx
                    u_cur = (u_cur + s_i) % r
                    steps += 1

                walk_lens.append(steps)
                if hit_flag:
                    hit_lens.append(steps)
                else:
                    miss_lens.append(steps)

        mle_data.append((alpha, hits, WALKS_PER_CELL))
        total_hits += hits
        total_verified += verified
        total_walks += WALKS_PER_CELL
        cell_out[str(alpha)] = {
            "alpha": alpha,
            "D": D,
            "walks": WALKS_PER_CELL,
            "hits": hits,
            "verified_hits": verified,
            "hit_rate": round(hits / WALKS_PER_CELL, 4),
            "mean_walk_steps": round(statistics.mean(walk_lens), 1),
            "mean_hit_steps": round(statistics.mean(hit_lens), 1) if hit_lens else None,
            "mean_miss_steps": round(statistics.mean(miss_lens), 1) if miss_lens else None,
        }

    c_hat, ci_lo, ci_hi, rmse = fit_mle_and_profile_ci(mle_data)
    for cinfo in cell_out.values():
        cinfo["fitted_hit_rate"] = round(-math.expm1(-c_hat * cinfo["alpha"]), 4)

    return {
        "map": map_name,
        "regime": regime,
        "table_mode": table_mode,
        "N": N,
        "sqrt_N": round(sqrt_N, 2),
        "c_mle": round(c_hat, 4),
        "ci95_profile": [round(ci_lo, 4), round(ci_hi, 4) if math.isfinite(ci_hi) else None],
        "fit_rmse": round(rmse, 4),
        "total_hits": total_hits,
        "total_verified": total_verified,
        "total_walks": total_walks,
        "cells": cell_out,
    }


def main():
    t0 = time.perf_counter()
    p, b, r = P_FIELD, B_CURVE, R_ORDER
    P = None
    for x in range(1, 200):
        y = tonelli_shanks((x * x * x + b) % p, p)
        if y is not None and y != 0:
            cand = (x, y)
            if ec_mul_j0(r, cand, p) is None:
                P = cand
                break
    assert P is not None

    # Verify hardcoded 22-bit prime-order CM curve and endomorphism explicitly
    assert (P[1] * P[1] - (P[0] ** 3 + b)) % p == 0
    assert ec_mul_j0(r, P, p) is None
    w = find_cube_root_of_unity(p)
    lam_c = find_cube_root_of_unity(r)
    phi_P = ((w * P[0]) % p, P[1])
    lam = lam_c if ec_mul_j0(lam_c, P, p) == phi_P else (lam_c * lam_c) % r
    assert ec_mul_j0(lam, P, p) == phi_P
    lam2 = (lam * lam) % r
    g6_mults = (1, r - 1, lam, r - lam, lam2, r - lam2)

    N_g6 = (r - 1) // 6 + 1
    N_neg = (r - 1) // 2 + 1
    pow2_P = build_pow2_table(P, p, bits=23)

    configs = [
        ("g6", "large", N_g6, SEED + 100000),
        ("g6", "small", N_g6, SEED + 200000),
        ("negation", "large", N_neg, SEED + 300000),
        ("negation", "small", N_neg, SEED + 400000),
    ]

    arm_a_results = {}
    arm_b_results = {}
    free_walks = {}
    total_verified = 0
    total_hits = 0
    total_walks = 0

    for map_name, regime, N, sbase in configs:
        key = f"{map_name}_{regime}"
        free_walks[key] = measure_free_walk_lengths(map_name, regime, sbase, p, r, P, N)

        res_a = measure_hit_law(
            map_name, regime, sbase + 50000, p, r, P, pow2_P, N, g6_mults,
            table_mode="same_regime", alphas=ALPHAS,
        )
        arm_a_results[key] = res_a
        total_verified += res_a["total_verified"]
        total_hits += res_a["total_hits"]
        total_walks += res_a["total_walks"]

        res_b = measure_hit_law(
            map_name, regime, sbase + 80000, p, r, P, pow2_P, N, g6_mults,
            table_mode="uniform", alphas=ALPHAS,
        )
        arm_b_results[key] = res_b
        total_verified += res_b["total_verified"]
        total_hits += res_b["total_hits"]
        total_walks += res_b["total_walks"]

    # Low-alpha uniform-table calibration for negation_small so its huge c is resolved cleanly
    neg_small_uniform_low_alpha = measure_hit_law(
        "negation", "small", SEED + 950000, p, r, P, pow2_P, N_neg, g6_mults,
        table_mode="uniform", alphas=LOW_ALPHAS,
    )
    total_verified += neg_small_uniform_low_alpha["total_verified"]
    total_hits += neg_small_uniform_low_alpha["total_hits"]
    total_walks += neg_small_uniform_low_alpha["total_walks"]

    # Quantify shifts between small and large jump regimes for both table arms
    shifts = {"same_regime_table": {}, "uniform_table": {}}
    for map_name in ("g6", "negation"):
        w_sm = free_walks[f"{map_name}_small"]["mean_over_sqrtN"]
        w_lg = free_walks[f"{map_name}_large"]["mean_over_sqrtN"]
        for arm_label, arm_dict in (
            ("same_regime_table", arm_a_results),
            ("uniform_table", arm_b_results),
        ):
            c_sm = arm_dict[f"{map_name}_small"]["c_mle"]
            c_lg = arm_dict[f"{map_name}_large"]["c_mle"]
            # For uniform_table negation_small, use the low-alpha resolved c_mle if main grid saturated
            c_sm_eff = (
                neg_small_uniform_low_alpha["c_mle"]
                if (arm_label == "uniform_table" and map_name == "negation")
                else c_sm
            )
            shifts[arm_label][map_name] = {
                "c_large": c_lg,
                "c_small": c_sm_eff,
                "c_ratio_small_over_large": round(c_sm_eff / c_lg, 4),
                "free_walk_large_over_sqrtN": w_lg,
                "free_walk_small_over_sqrtN": w_sm,
                "walk_length_ratio_small_over_large": round(w_sm / w_lg, 4),
                "c_efficiency_per_walk_len_large": round(c_lg / w_lg, 4),
                "c_efficiency_per_walk_len_small": round(c_sm_eff / w_sm, 4),
            }

    elapsed = time.perf_counter() - t0
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_rss_mb = ru / (1024.0 * 1024.0) if sys.platform == "darwin" else ru / 1024.0
    all_verified = (total_verified == total_hits)
    assert all_verified

    summary = {
        "ok": True,
        "seed": SEED,
        "curve": {
            "p": p, "b": b, "r": r, "h": 1, "P": list(P),
            "N_g6": N_g6, "N_neg": N_neg,
        },
        "L_jumps": L_JUMPS,
        "alphas": list(ALPHAS),
        "low_alphas_neg_small_uniform": list(LOW_ALPHAS),
        "walks_per_cell": WALKS_PER_CELL,
        "free_walks_per_config": FREE_WALKS,
        "elapsed_s": round(elapsed, 3),
        "peak_rss_mb": round(peak_rss_mb, 2),
        "all_verified": all_verified,
        "total_walks": total_walks,
        "total_hits_verified": total_verified,
        "free_walk_lengths": free_walks,
        "arm_a_same_regime_table": arm_a_results,
        "arm_b_uniform_table": arm_b_results,
        "arm_b_neg_small_low_alpha": neg_small_uniform_low_alpha,
        "regime_shifts": shifts,
    }
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

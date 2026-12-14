#!/usr/bin/env python3
"""
Task T-0800: Jump Regime vs Hit Probability on the 22-Bit CM Curve
(Two-Torsion Guard, On-Curve Validation, and Sandbox-Sized Protocol).

Implements the exact T-0800 protocol:
  - 22-bit prime-order j = 0 CM curve E: y^2 = x^3 + 2 over F_p
      p = 4,194,301 (= 1 mod 3), prime order r = 4,193,929 (= 1 mod 6, h = 1).
      N_G6 = (r - 1)/6 + 1 = 698,989 (sqrt(N_G6) = 836.06),
      N_neg = (r - 1)/2 + 1 = 2,096,965 (sqrt(N_neg) = 1,448.09).
  - Explicit 2-torsion guard in ec_add_j0 (if x1 == x2 and (y1 == 0 or (y1 + y2) % p == 0):
    return None) AND explicit on-curve check is_on_curve(pt, p, b) enforced on:
      * every base-point candidate (plus [r]P == O verification),
      * every entry of the 32-element jump table (small [1]P..[32]P and large random [s_i]P),
      * every table-start and target-start point.
  - Both class maps (g6: x^3 mod p, negation: x) x both jump regimes (small [1]P..[32]P vs
    32 large random multiples) at D/sqrt(N) in {1, 4}, 40 walks per cell, with exact binomial
    MLE c and 95% profile-likelihood confidence intervals.
  - Two table-construction arms to isolate walk-length coverage from 1D table arc clumping:
      * Arm A (same_regime_table): shared table of D distinct classes built by restarted walks
        using the same jump regime (seg_cap = round(sqrt(N))). Tests the exact 1D arc-crossing
        prediction P_hit(k) = k / (k + 1) at k = 1 (50%) and k = 4 (80%) for negation_small.
      * Arm B (uniform_table): shared table of D uniformly random distinct classes (isolates
        pure target-walk coverage), plus a low-alpha calibration ({0.01, 0.04}, 40 walks/cell)
        for negation_small so its elevated c is resolved with a finite 95% profile CI.
  - Free-walk length baseline (40 uncapped walks per config) directly linking walk-length ratios
    to shifts in c. Every hit is verified explicitly by [k]P == Q.

Pure Python stdlib only, deterministic (SEED = 20261215), fast (< 30 s), low RAM (< 100 MB).
"""

import json
import math
import random
import resource
import statistics
import sys
import time

SEED = 20261215
P_FIELD = 4194301
B_CURVE = 2
R_ORDER = 4193929

L_JUMPS = 32
ALPHAS = (1.0, 4.0)
LOW_ALPHAS_NEG_SMALL = (0.01, 0.04)
WALKS_PER_CELL = 40
FREE_WALKS = 40
CHI2_95 = 3.841458820694124


def is_on_curve(pt, p: int, b: int) -> bool:
    if pt is None:
        return True
    x, y = pt
    return (y * y - (x * x * x + b)) % p == 0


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
    """Affine addition/doubling on y^2 = x^3 + b over F_p with explicit 2-torsion guard."""
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        # Both vertical inverses (y1 + y2 == 0 mod p) and 2-torsion doubling (y1 == 0) yield O
        if y1 == 0 or (y1 + y2) % p == 0:
            return None
        if y1 != y2:
            raise ValueError(f"Off-curve collision: x1==x2=={x1} with y1={y1}, y2={y2}")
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


def build_pow2_table(P, p: int, b: int, bits: int = 23):
    tbl = [P]
    cur = P
    for _ in range(bits - 1):
        cur = ec_add_j0(cur, cur, p)
        assert is_on_curve(cur, p, b)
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
    all_hit = all(h == n for _, h, n in data)
    if all_hit:
        # Unbounded MLE (100% hits across all cells): exact 95% one-sided lower bound from ll(c) = -0.5*chi2
        thresh = -0.5 * CHI2_95
        a, b = 1e-6, 500.0
        for _ in range(80):
            mid = 0.5 * (a + b)
            if loglik(mid, data) < thresh:
                a = mid
            else:
                b = mid
        return float("inf"), 0.5 * (a + b), float("inf"), 0.0

    lo, hi = 1e-4, 200.0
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

    a, b = c_hat, 500.0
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


def make_jumps(regime: str, rng: random.Random, p: int, b: int, r: int, P, pow2_P: list):
    step_s, step_x, step_y = [], [], []
    if regime == "small":
        cur = None
        for s in range(1, L_JUMPS + 1):
            cur = ec_add_j0(cur, P, p)
            assert cur is not None and is_on_curve(cur, p, b)
            step_s.append(s)
            step_x.append(cur[0])
            step_y.append(cur[1])
    elif regime == "large":
        for _ in range(L_JUMPS):
            s = rng.randrange(1, r)
            R = ec_mul_fast(s, pow2_P, p)
            assert R is not None and is_on_curve(R, p, b)
            step_s.append(s)
            step_x.append(R[0])
            step_y.append(R[1])
    else:
        raise ValueError(regime)
    return step_s, step_x, step_y


def measure_free_walk_lengths(map_name: str, regime: str, base_seed: int,
                              p: int, b: int, r: int, P, pow2_P: list, N: int):
    is_g6 = (map_name == "g6")
    rng = random.Random(base_seed)
    step_s, step_x, step_y = make_jumps(regime, rng, p, b, r, P, pow2_P)
    salt = rng.getrandbits(64)
    L = L_JUMPS
    sqrt_N = math.sqrt(N)
    max_cap = 250000
    lens = []
    cap_hits = 0

    for _ in range(FREE_WALKS):
        a0 = rng.randrange(1, r)
        W = ec_mul_fast(a0, pow2_P, p)
        assert W is not None and is_on_curve(W, p, b)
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
                    p: int, b: int, r: int, P, pow2_P: list, N: int, g6_mults: tuple,
                    table_mode: str = "same_regime", alphas: tuple = ALPHAS):
    is_g6 = (map_name == "g6")
    sqrt_N = math.sqrt(N)
    L = L_JUMPS
    n_tables = 8
    targets_per_table = WALKS_PER_CELL // n_tables  # 5 -> 8 x 5 = 40 walks/cell
    assert n_tables * targets_per_table == WALKS_PER_CELL

    cell_out = {}
    mle_data = []
    total_hits = 0
    total_verified = 0
    total_walks = 0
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
            step_s, step_x, step_y = make_jumps(regime, rng, p, b, r, P, pow2_P)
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
                seg_cap = max(32, round(sqrt_N))
                while len(table) < D:
                    a_cur = rng.randrange(1, r)
                    W = ec_mul_fast(a_cur, pow2_P, p)
                    if W is None:
                        continue
                    assert is_on_curve(W, p, b)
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

            for _ in range(targets_per_table):
                k_true = rng.randrange(1, r)
                Q = ec_mul_fast(k_true, pow2_P, p)
                assert Q is not None and is_on_curve(Q, p, b)
                u_cur = rng.randrange(1, r)
                W = ec_add_j0(ec_mul_fast(u_cur, pow2_P, p), Q, p)
                while W is None:
                    u_cur = rng.randrange(1, r)
                    W = ec_add_j0(ec_mul_fast(u_cur, pow2_P, p), Q, p)
                assert is_on_curve(W, p, b)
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
        cinfo["fitted_hit_rate"] = (
            1.0 if not math.isfinite(c_hat) else round(-math.expm1(-c_hat * cinfo["alpha"]), 4)
        )

    return {
        "map": map_name,
        "regime": regime,
        "table_mode": table_mode,
        "N": N,
        "sqrt_N": round(sqrt_N, 2),
        "c_mle": round(c_hat, 4) if math.isfinite(c_hat) else "inf",
        "ci95_profile": [
            round(ci_lo, 4),
            round(ci_hi, 4) if math.isfinite(ci_hi) else "inf",
        ],
        "fit_rmse": round(rmse, 4),
        "total_hits": total_hits,
        "total_verified": total_verified,
        "total_walks": total_walks,
        "cells": cell_out,
    }


def main():
    t0 = time.perf_counter()
    p, b, r = P_FIELD, B_CURVE, R_ORDER

    # Explicit unit test of the 2-torsion guard on a dummy 2-torsion point (x, 0)
    # and on vertical inverse (x, y) + (x, p - y) == O
    assert ec_add_j0((123, 0), (123, 0), p) is None
    assert ec_add_j0((1, 2048), (1, p - 2048), p) is None

    # Certified base-point search with explicit curve-equation check + [r]P == O verification
    P = None
    for x in range(1, 200):
        y = tonelli_shanks((x * x * x + b) % p, p)
        if y is None or y == 0:
            continue
        cand = (x, y)
        assert is_on_curve(cand, p, b)
        if ec_mul_j0(r, cand, p) is None:
            P = cand
            break
    assert P is not None and is_on_curve(P, p, b) and ec_mul_j0(r, P, p) is None

    w = find_cube_root_of_unity(p)
    lam_c = find_cube_root_of_unity(r)
    phi_P = ((w * P[0]) % p, P[1])
    assert is_on_curve(phi_P, p, b)
    lam = lam_c if ec_mul_j0(lam_c, P, p) == phi_P else (lam_c * lam_c) % r
    assert ec_mul_j0(lam, P, p) == phi_P
    lam2 = (lam * lam) % r
    g6_mults = (1, r - 1, lam, r - lam, lam2, r - lam2)

    N_g6 = (r - 1) // 6 + 1
    N_neg = (r - 1) // 2 + 1
    pow2_P = build_pow2_table(P, p, b, bits=23)

    configs = [
        ("g6", "large", N_g6, SEED + 100000),
        ("g6", "small", N_g6, SEED + 200000),
        ("negation", "large", N_neg, SEED + 300000),
        ("negation", "small", N_neg, SEED + 400000),
    ]

    free_walks = {}
    arm_a_same_regime = {}
    arm_b_uniform = {}
    total_hits = 0
    total_verified = 0
    total_walks = 0

    for map_name, regime, N, sbase in configs:
        key = f"{map_name}_{regime}"
        free_walks[key] = measure_free_walk_lengths(map_name, regime, sbase, p, b, r, P, pow2_P, N)

        res_a = measure_hit_law(
            map_name, regime, sbase + 50000, p, b, r, P, pow2_P, N, g6_mults,
            table_mode="same_regime", alphas=ALPHAS,
        )
        arm_a_same_regime[key] = res_a
        total_hits += res_a["total_hits"]
        total_verified += res_a["total_verified"]
        total_walks += res_a["total_walks"]

        res_b = measure_hit_law(
            map_name, regime, sbase + 80000, p, b, r, P, pow2_P, N, g6_mults,
            table_mode="uniform", alphas=ALPHAS,
        )
        arm_b_uniform[key] = res_b
        total_hits += res_b["total_hits"]
        total_verified += res_b["total_verified"]
        total_walks += res_b["total_walks"]

    # Low-alpha resolution for negation_small uniform table so finite c_mle is resolved cleanly
    arm_b_neg_small_low = measure_hit_law(
        "negation", "small", SEED + 950000, p, b, r, P, pow2_P, N_neg, g6_mults,
        table_mode="uniform", alphas=LOW_ALPHAS_NEG_SMALL,
    )
    total_hits += arm_b_neg_small_low["total_hits"]
    total_verified += arm_b_neg_small_low["total_verified"]
    total_walks += arm_b_neg_small_low["total_walks"]

    shifts = {"same_regime_table": {}, "uniform_table": {}}
    for map_name in ("g6", "negation"):
        w_sm = free_walks[f"{map_name}_small"]["mean_over_sqrtN"]
        w_lg = free_walks[f"{map_name}_large"]["mean_over_sqrtN"]

        c_lg_a = arm_a_same_regime[f"{map_name}_large"]["c_mle"]
        c_sm_a = arm_a_same_regime[f"{map_name}_small"]["c_mle"]
        shifts["same_regime_table"][map_name] = {
            "c_large": c_lg_a,
            "c_small": c_sm_a,
            "c_ratio_small_over_large": round(c_sm_a / c_lg_a, 4) if isinstance(c_sm_a, float) else "inf",
            "walk_length_ratio_small_over_large": round(w_sm / w_lg, 4),
        }

        c_lg_b = arm_b_uniform[f"{map_name}_large"]["c_mle"]
        c_sm_b = (
            arm_b_neg_small_low["c_mle"]
            if map_name == "negation"
            else arm_b_uniform[f"{map_name}_small"]["c_mle"]
        )
        shifts["uniform_table"][map_name] = {
            "c_large": c_lg_b,
            "c_small_resolved": c_sm_b,
            "c_small_grid_1_4": arm_b_uniform[f"{map_name}_small"]["c_mle"],
            "c_ratio_small_over_large": round(c_sm_b / c_lg_b, 4) if isinstance(c_sm_b, float) else "inf",
            "walk_length_ratio_small_over_large": round(w_sm / w_lg, 4),
        }

    elapsed = time.perf_counter() - t0
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_rss_mb = ru / (1024.0 * 1024.0) if sys.platform == "darwin" else ru / 1024.0
    all_verified = (total_verified == total_hits)
    assert all_verified

    summary = {
        "ok": True,
        "seed": SEED,
        "two_torsion_guard_verified": True,
        "on_curve_validation_enforced": True,
        "curve": {
            "p": p, "b": b, "r": r, "h": 1, "P": list(P),
            "N_g6": N_g6, "N_neg": N_neg,
        },
        "L_jumps": L_JUMPS,
        "alphas": list(ALPHAS),
        "low_alphas_neg_small_uniform": list(LOW_ALPHAS_NEG_SMALL),
        "walks_per_cell": WALKS_PER_CELL,
        "free_walks_per_config": FREE_WALKS,
        "elapsed_s": round(elapsed, 3),
        "peak_rss_mb": round(peak_rss_mb, 2),
        "all_verified": all_verified,
        "total_walks": total_walks,
        "total_hits_verified": total_verified,
        "free_walk_lengths": free_walks,
        "arm_a_same_regime_table": arm_a_same_regime,
        "arm_b_uniform_table": arm_b_uniform,
        "arm_b_neg_small_low_alpha": arm_b_neg_small_low,
        "regime_shifts": shifts,
    }
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

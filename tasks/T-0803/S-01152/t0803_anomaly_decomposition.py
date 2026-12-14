#!/usr/bin/env python3
"""
Task T-0803: Campaign-Level Decomposition of the Small-Jump Negation Anomaly
(Hit-Law Depression vs Walk-Length Inflation on the Verified 24-Bit CM Curve).

Protocol:
  - Verified 24-bit prime-order j = 0 CM curve (matching S-01139 / S-01141 / S-01142):
      E : y^2 = x^3 + 7 over F_p, p = 16,777,213 (= 1 mod 3),
      prime order r = 16,770,451 (h = 1), generator P = (6, 8949508),
      verified explicitly by curve equation + [r]P == O.
      Negation quotient size N = (r - 1) / 2 + 1 = 8,385,226 (sqrt(N) = 2,895.73).
  - Shared-table negation-quotient campaign:
      * M = 4 targets per trial, 20 trials per regime (80 target solves per regime, 160 total).
      * Shared table size D = round(sqrt(M * N)) = 5,791 distinct negation classes (key = x),
        so alpha = D / sqrt(N) = 2.0 and theoretical baseline 2 * sqrt(M * N) = 11,582.90.
      * Two jump regimes (L = 32):
          - small: deterministic JUMP_MULT = [1, 2, ..., 32], JUMP_PTS = [[1]P..[32]P]
          - large: 32 uniform random multipliers in [1, r - 1] (fresh per trial)
      * Cap-free pure additive negation walks W_{t+1} = W_t + [JUMP_MULT[idx]]P with exact
        scalar accumulation a = (a + JUMP_MULT[idx]) % r (fixing the a+1 handoff bug) and
        safe 2-torsion guard in ec_add_j0.
      * Every target runs cap-free walks until table hit (restarting only on genuine class
        self-collision x in seen); every hit recovers k via ((a_tab - u) % r, (-a_tab - u) % r)
        and asserts [k]P == Q and k == k_true.
  - Exact multiplicative decomposition of search work:
      search_steps = M * attempts_per_target * mean_walk_length
      (reported alongside exact hit-walk vs miss-walk lengths, empirical P_hit = 1/attempts,
       implied hit constant c_eff = -ln(1 - P_hit) / alpha, and comparison against the
       S-01142 / S-01119 predicted product and T-0779 15-45x anomaly).

Pure Python stdlib only, deterministic (SEED = 20261214), cap-free, fast (< 90 s), low RAM (< 100 MB).
"""

import json
import math
import random
import resource
import statistics
import sys
import time

SEED = 20261214
P_FIELD = 16777213
B_CURVE = 7
R_ORDER = 16770451

L_JUMPS = 32
M_TARGETS = 4
N_TRIALS = 20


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
        b_val = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b_val * b_val) % p, (t * b_val * b_val) % p, (r * b_val) % p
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
        if y1 != y2:
            raise ValueError(f"Off-curve collision at x={x1}: y1={y1}, y2={y2}")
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


def build_pow2_table(P, p: int, b: int, bits: int = 25):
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


def make_jump_table(regime: str, rng: random.Random, p: int, b: int, r: int, P, pow2_P: list):
    mults, xs, ys = [], [], []
    if regime == "small":
        cur = None
        for s in range(1, L_JUMPS + 1):
            cur = ec_add_j0(cur, P, p)
            assert cur is not None and is_on_curve(cur, p, b)
            mults.append(s)
            xs.append(cur[0])
            ys.append(cur[1])
    elif regime == "large":
        for _ in range(L_JUMPS):
            s = rng.randrange(1, r)
            R = ec_mul_fast(s, pow2_P, p)
            assert R is not None and is_on_curve(R, p, b)
            mults.append(s)
            xs.append(R[0])
            ys.append(R[1])
    else:
        raise ValueError(regime)
    return tuple(mults), tuple(xs), tuple(ys)


def run_campaign(regime: str, base_seed: int, p: int, b: int, r: int, P, pow2_P: list,
                 N: int, D: int):
    """
    Run 20 cap-free trials of M = 4 targets with shared table of D = round(sqrt(M*N)) classes.
    Returns exact per-trial and aggregate statistics for build steps, search steps, total steps,
    attempts per target, walk lengths (all / hit / miss), and 100% solve verification.
    """
    sqrt_N = math.sqrt(N)
    two_sqrt_MN = 2.0 * math.sqrt(M_TARGETS * N)
    _pow = pow
    L_mask = L_JUMPS - 1  # 31 (L = 32)
    assert L_JUMPS == 32

    trial_totals = []
    trial_builds = []
    trial_searches = []
    trial_attempts = []
    all_walk_lens = []
    hit_walk_lens = []
    miss_walk_lens = []
    table_restarts_list = []

    total_targets = 0
    total_verified = 0

    for tr in range(N_TRIALS):
        rng = random.Random(base_seed + 1000 * tr)
        step_s, step_x, step_y = make_jump_table(regime, rng, p, b, r, P, pow2_P)
        salt = rng.getrandbits(64)

        # 1. Build shared table of D distinct negation classes (key = x), cap-free
        table = {}
        build_steps = 0
        table_restarts = 0
        while len(table) < D:
            a_cur = rng.randrange(1, r)
            W = ec_mul_fast(a_cur, pow2_P, p)
            if W is None:
                continue
            wx, wy = W
            if wx in table:
                continue
            table[wx] = a_cur
            table_restarts += 1
            while len(table) < D:
                h = ((wx ^ salt) * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
                idx = (h ^ (h >> 32)) & L_mask
                rx = step_x[idx]
                ry = step_y[idx]
                if wx == rx:
                    if wy == 0 or (wy + ry) % p == 0:
                        break
                    lam = (3 * wx * wx * _pow(2 * wy, -1, p)) % p
                else:
                    lam = ((ry - wy) * _pow(rx - wx, -1, p)) % p
                nx = (lam * lam - wx - rx) % p
                wy = (lam * (wx - nx) - wy) % p
                wx = nx
                a_cur = (a_cur + step_s[idx]) % r
                build_steps += 1
                if wx in table:
                    break
                table[wx] = a_cur

        assert len(table) == D
        table_restarts_list.append(table_restarts)

        # 2. Solve M = 4 independent random targets using cap-free walks (restarting on self-collision)
        search_steps = 0
        tr_attempts = 0
        for _ in range(M_TARGETS):
            k_true = rng.randrange(1, r)
            Q = ec_mul_fast(k_true, pow2_P, p)
            assert Q is not None and is_on_curve(Q, p, b)
            solved_k = None

            while solved_k is None:
                tr_attempts += 1
                u_cur = rng.randrange(1, r)
                W = ec_add_j0(ec_mul_fast(u_cur, pow2_P, p), Q, p)
                while W is None:
                    u_cur = rng.randrange(1, r)
                    W = ec_add_j0(ec_mul_fast(u_cur, pow2_P, p), Q, p)
                wx, wy = W
                seen = set()
                seen_add = seen.add
                steps = 0

                while True:
                    a_tab = table.get(wx)
                    if a_tab is not None:
                        c1 = (a_tab - u_cur) % r
                        if ec_mul_fast(c1, pow2_P, p) == Q:
                            solved_k = c1
                        else:
                            c2 = (-a_tab - u_cur) % r
                            if ec_mul_fast(c2, pow2_P, p) == Q:
                                solved_k = c2
                        assert solved_k is not None and solved_k == k_true
                        assert ec_mul_j0(solved_k, P, p) == Q
                        hit_walk_lens.append(steps)
                        all_walk_lens.append(steps)
                        search_steps += steps
                        break

                    if wx in seen:
                        miss_walk_lens.append(steps)
                        all_walk_lens.append(steps)
                        search_steps += steps
                        break
                    seen_add(wx)

                    h = ((wx ^ salt) * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
                    idx = (h ^ (h >> 32)) & L_mask
                    rx = step_x[idx]
                    ry = step_y[idx]
                    if wx == rx:
                        if wy == 0 or (wy + ry) % p == 0:
                            miss_walk_lens.append(steps)
                            all_walk_lens.append(steps)
                            search_steps += steps
                            break
                        lam = (3 * wx * wx * _pow(2 * wy, -1, p)) % p
                    else:
                        lam = ((ry - wy) * _pow(rx - wx, -1, p)) % p
                    nx = (lam * lam - wx - rx) % p
                    wy = (lam * (wx - nx) - wy) % p
                    wx = nx
                    u_cur = (u_cur + step_s[idx]) % r
                    steps += 1

            total_targets += 1
            total_verified += 1

        trial_builds.append(build_steps)
        trial_searches.append(search_steps)
        trial_totals.append(build_steps + search_steps)
        trial_attempts.append(tr_attempts / M_TARGETS)

    mean_total = statistics.mean(trial_totals)
    sd_total = statistics.stdev(trial_totals)
    se_total = sd_total / math.sqrt(N_TRIALS)
    ratio_mean = mean_total / two_sqrt_MN
    ratio_ci95 = [
        round((mean_total - 1.96 * se_total) / two_sqrt_MN, 4),
        round((mean_total + 1.96 * se_total) / two_sqrt_MN, 4),
    ]

    mean_attempts = statistics.mean(trial_attempts)
    emp_p_hit = len(hit_walk_lens) / len(all_walk_lens)
    alpha = D / sqrt_N
    c_eff = -math.log(1.0 - emp_p_hit) / alpha if emp_p_hit < 1.0 else float("inf")

    mean_walk = statistics.mean(all_walk_lens)
    mean_hit_walk = statistics.mean(hit_walk_lens)
    mean_miss_walk = statistics.mean(miss_walk_lens) if miss_walk_lens else None

    return {
        "regime": regime,
        "trials": N_TRIALS,
        "M": M_TARGETS,
        "D": D,
        "alpha": round(alpha, 4),
        "targets_total": total_targets,
        "targets_verified": total_verified,
        "total_walks_run": len(all_walk_lens),
        "hit_walks": len(hit_walk_lens),
        "miss_walks": len(miss_walk_lens),
        "mean_table_segments": round(statistics.mean(table_restarts_list), 2),
        "mean_build_steps": round(statistics.mean(trial_builds), 1),
        "mean_search_steps": round(statistics.mean(trial_searches), 1),
        "mean_total_steps": round(mean_total, 1),
        "median_total_steps": round(statistics.median(trial_totals), 1),
        "sd_total_steps": round(sd_total, 1),
        "ratio_to_2sqrtMN": round(ratio_mean, 4),
        "ratio_to_2sqrtMN_ci95": ratio_ci95,
        "mean_attempts_per_target": round(mean_attempts, 4),
        "empirical_p_hit_per_attempt": round(emp_p_hit, 4),
        "implied_c_eff": round(c_eff, 4) if math.isfinite(c_eff) else "inf",
        "mean_walk_length": round(mean_walk, 1),
        "mean_walk_over_sqrtN": round(mean_walk / sqrt_N, 4),
        "mean_hit_walk_length": round(mean_hit_walk, 1),
        "mean_hit_walk_over_sqrtN": round(mean_hit_walk / sqrt_N, 4),
        "mean_miss_walk_length": round(mean_miss_walk, 1) if mean_miss_walk is not None else None,
        "mean_miss_walk_over_sqrtN": round(mean_miss_walk / sqrt_N, 4) if mean_miss_walk is not None else None,
    }


def main():
    t0 = time.perf_counter()
    p, b, r = P_FIELD, B_CURVE, R_ORDER

    # Unit check of 2-torsion guard
    assert ec_add_j0((42, 0), (42, 0), p) is None

    # Find and verify prime-order generator P on y^2 = x^3 + 7 mod 16777213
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

    N = (r - 1) // 2 + 1
    sqrt_N = math.sqrt(N)
    D = round(math.sqrt(M_TARGETS * N))
    two_sqrt_MN = 2.0 * math.sqrt(M_TARGETS * N)
    pow2_P = build_pow2_table(P, p, b, bits=25)

    res_large = run_campaign("large", SEED + 100000, p, b, r, P, pow2_P, N, D)
    res_small = run_campaign("small", SEED + 200000, p, b, r, P, pow2_P, N, D)

    # Exact campaign-level multiplicative decomposition
    total_ratio = res_small["mean_total_steps"] / res_large["mean_total_steps"]
    search_ratio = res_small["mean_search_steps"] / res_large["mean_search_steps"]
    attempts_ratio = res_small["mean_attempts_per_target"] / res_large["mean_attempts_per_target"]
    walk_ratio = res_small["mean_walk_length"] / res_large["mean_walk_length"]
    exact_search_product = attempts_ratio * walk_ratio

    # Comparison against S-01142 / S-01119 reference factors:
    #   S-01142: c_large = 1.03, c_small = 0.27 -> c ratio = 3.815
    #   At alpha = 2.0, P_hit(large) = 1 - exp(-2*1.03) = 0.8726, P_hit(small) = 1 - exp(-2*0.27) = 0.4173
    #   so predicted attempts ratio at alpha = 2 is 0.8726 / 0.4173 = 2.091 (nonlinear vs linear c ratio 3.815).
    c_ratio_s01142 = 1.03 / 0.27
    p_hit_pred_large = 1.0 - math.exp(-1.03 * (D / sqrt_N))
    p_hit_pred_small = 1.0 - math.exp(-0.27 * (D / sqrt_N))
    attempts_ratio_s01142_at_alpha2 = p_hit_pred_large / p_hit_pred_small

    # Log-share of total search excess attributable to each mechanism
    log_search = math.log(search_ratio)
    share_attempts_pct = 100.0 * math.log(attempts_ratio) / log_search
    share_walk_pct = 100.0 * math.log(walk_ratio) / log_search

    elapsed = time.perf_counter() - t0
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_rss_mb = ru / (1024.0 * 1024.0) if sys.platform == "darwin" else ru / 1024.0

    total_targets = res_large["targets_total"] + res_small["targets_total"]
    total_verified = res_large["targets_verified"] + res_small["targets_verified"]
    all_verified = (total_verified == total_targets)
    assert all_verified

    summary = {
        "ok": True,
        "seed": SEED,
        "curve": {
            "p": p, "b": b, "r": r, "h": 1, "P": list(P),
            "N_neg": N, "sqrt_N": round(sqrt_N, 2),
            "M": M_TARGETS, "D": D, "two_sqrt_MN": round(two_sqrt_MN, 2),
        },
        "cap_free": True,
        "trials_per_regime": N_TRIALS,
        "all_verified": all_verified,
        "total_solves_verified": total_verified,
        "elapsed_s": round(elapsed, 3),
        "peak_rss_mb": round(peak_rss_mb, 2),
        "large_regime": res_large,
        "small_regime": res_small,
        "decomposition": {
            "total_steps_ratio_small_over_large": round(total_ratio, 4),
            "search_steps_ratio_small_over_large": round(search_ratio, 4),
            "attempts_ratio_small_over_large": round(attempts_ratio, 4),
            "walk_length_ratio_small_over_large": round(walk_ratio, 4),
            "exact_product_attempts_x_walk": round(exact_search_product, 4),
            "product_over_observed_search_ratio": round(exact_search_product / search_ratio, 6),
            "c_ratio_empirical": round(
                res_large["implied_c_eff"] / res_small["implied_c_eff"], 4
            ) if isinstance(res_large["implied_c_eff"], float) and isinstance(res_small["implied_c_eff"], float) else None,
            "s01142_c_ratio_ref": round(c_ratio_s01142, 4),
            "s01142_pred_attempts_ratio_at_alpha2": round(attempts_ratio_s01142_at_alpha2, 4),
            "s01142_linear_c_x_observed_walk": round(c_ratio_s01142 * walk_ratio, 2),
            "s01142_nonlinear_attempts_x_observed_walk": round(attempts_ratio_s01142_at_alpha2 * walk_ratio, 2),
            "s01142_x_s01119_5x_walk_pred": round(c_ratio_s01142 * (8.0 / 1.6), 2),
            "log_variance_share_attempts_pct": round(share_attempts_pct, 2),
            "log_variance_share_walk_length_pct": round(share_walk_pct, 2),
        },
    }
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

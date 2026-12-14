#!/usr/bin/env python3
"""
Task T-0787: 22-Bit General-Curve Negation-Quotient Multi-Target Campaign
(Second-Size Confirmation of the 2*sqrt(M*N) Cross-Family Law).

Builds a genuine 22-bit general prime-order short-Weierstrass curve y^2 = x^3 + a*x + b
over F_p (p ~ 2^22, a != 0, j not in {0, 1728}, prime order r ~ 4.19e6 > 2e6, cofactor h = 1,
N_neg = (r - 1)/2 + 1 ~ 2.10e6, sqrt(N_neg) ~ 1448), certified unconditionally via Hasse-interval
BSGS + primality + [r]P == O on three independent points (since r > 4*sqrt(p), r is the unique
multiple of r in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]).

Runs the shared-table negation-quotient campaign with calibrated large random jumps (L = 128
uniform offsets in [1, r-1]) across M in {1, 4, 16}, 20 trials per cell, D = round(sqrt(M*N)),
sign-consistent W = [u]P + [sQ]Q tracking, exact two-candidate class recovery, immediate
local-cycle restart, and 100% [k]P == Q verification on all 420 targets.

Reports per-cell build cost (exact D), search steps, total steps, per-target steps, ratio to
2*sqrt(M*N) with 95% CIs, success rate, total EC group ops including restarts, and comparisons
against both S-01123 (20-bit negation: 1.379/1.125/1.214) and S-01089 (22-bit G6: N_G6 = 698,989,
single-solve = 1,622, per-target/single = 1.000, 0.617, 0.276).

Pure Python stdlib only, deterministic (seed 20261214), fast (~3-5 s), low RAM (< 50 MB).
"""

import json
import math
import random
import resource
import statistics
import sys
import time

SEED = 20261214
TRIALS = 20
M_VALUES = (1, 4, 16)
L_BRANCHES = 128

# Published references
S01123_NEG_20B = {
    "bits": 20,
    "N_neg": 524736,
    "ratios_M_1_4_16": {1: 1.379, 4: 1.125, 16: 1.214},
}
S01089_G6_22B = {
    "bits": 22,
    "N_G6": 698989,
    "r_G6": 6 * (698989 - 1) + 1,  # 4,193,929
    "single_solve_steps": 1622.0,
    "per_target_over_single": {1: 1.000, 4: 0.617, 16: 0.276},
    "ratio_range": (0.97, 1.20),
}


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for d in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == d:
            return True
        if n % d == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23):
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


class ShortWeierstrassCurve:
    """Exact short-Weierstrass curve y^2 = x^3 + a*x + b over F_p (p > 3)."""

    def __init__(self, p: int, a: int, b: int):
        self.p = p
        self.a = a % p
        self.b = b % p
        self.add_ops = 0
        disc = (4 * pow(self.a, 3, p) + 27 * pow(self.b, 2, p)) % p
        if disc == 0:
            raise ValueError("Singular curve")

    def is_on_curve(self, P) -> bool:
        if P is None:
            return True
        x, y = P
        p = self.p
        return (y * y - (x * x * x + self.a * x + self.b)) % p == 0

    def neg(self, P):
        return None if P is None else (P[0], (-P[1]) % self.p)

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            self.add_ops += 1
            lam = ((3 * x1 * x1 + self.a) * pow(2 * y1, -1, p)) % p
        else:
            self.add_ops += 1
            lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k: int, P):
        if k == 0 or P is None:
            return None
        if k < 0:
            P = self.neg(P)
            k = -k
        R = None
        Q = P
        while k > 0:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            k >>= 1
        return R

    def j_invariant(self) -> int:
        p = self.p
        num = (1728 * 4 * pow(self.a, 3, p)) % p
        den = (4 * pow(self.a, 3, p) + 27 * pow(self.b, 2, p)) % p
        return (num * pow(den, -1, p)) % p


def bsgs_hasse_order(curve: ShortWeierstrassCurve, P):
    """Find the unique multiple of ord(P) in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]."""
    p = curve.p
    h_rad = 2 * math.isqrt(p) + 2
    m = math.isqrt(2 * h_rad) + 2
    baby = {}
    cur = None
    for j in range(m + 1):
        if cur not in baby:
            baby[cur] = j
        cur = curve.add(cur, P)
    step = curve.mul(m, P)
    base_k = p + 1 - h_rad
    G = curve.mul(base_k, P)
    cands = []
    n_steps = (2 * h_rad) // m + 2
    for i in range(n_steps + 1):
        negG = curve.neg(G)
        if negG in baby:
            k = base_k + i * m + baby[negG]
            if abs(k - (p + 1)) <= h_rad and curve.mul(k, P) is None:
                cands.append(k)
        G = curve.add(G, step)
    cands = sorted(set(cands))
    return cands[0] if len(cands) == 1 else None


def find_general_22bit_prime_order_curve(seed: int):
    """Find a genuine 22-bit general prime-order curve y^2 = x^3 + a*x + b over a 22-bit prime
    p ~ 2^22 with a != 0, j not in {0, 1728}, prime order r > 4,190,000 (h = 1, N ~ 2.10e6,
    sqrt(N) ~ 1448), unconditionally certified by Hasse's theorem + [r]P == O."""
    # Largest prime <= 2^22 (4,194,304) is 4,194,301? Check primality downward from 2^22 - 1.
    p = (1 << 22) - 1
    while not is_prime(p):
        p -= 2
    rng = random.Random(seed)
    h_rad = 2 * math.isqrt(p) + 1
    for _ in range(500):
        a = rng.randrange(1, p)
        b = rng.randrange(1, p)
        if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
            continue
        curve = ShortWeierstrassCurve(p, a, b)
        j = curve.j_invariant()
        if j == 0 or j == 1728 % p:
            continue
        # Collect 3 distinct affine points on E(F_p)
        pts = []
        for x in range(1, 200):
            rhs = (x * x * x + a * x + b) % p
            y = tonelli_shanks(rhs, p)
            if y is not None and y != 0:
                pts.append((x, y))
                if len(pts) == 3:
                    break
        if len(pts) < 3:
            continue
        r = bsgs_hasse_order(curve, pts[0])
        if r is None or r == p or r < 4190000:
            continue
        if is_prime(r) and abs(r - (p + 1)) <= h_rad and r > 4 * math.isqrt(p):
            # Unconditional Hasse certification: since r is prime, [r]P == O, |r-(p+1)| <= 2*sqrt(p),
            # and r > 4*sqrt(p), r is the UNIQUE multiple of ord(P)=r in the Hasse interval, so #E(F_p) = r.
            assert all(curve.is_on_curve(pt) and curve.mul(r, pt) is None for pt in pts)
            P = pts[0]
            assert curve.add(P, P) == curve.mul(2, P)
            assert curve.mul(r - 1, P) == curve.neg(P)
            curve.add_ops = 0  # reset op counter before campaign starts
            return {
                "p": p,
                "a": a,
                "b": b,
                "j_invariant": j,
                "order_n": r,
                "r": r,
                "h": 1,
                "N": (r - 1) // 2 + 1,
                "sqrt_N": round(math.sqrt((r - 1) // 2 + 1), 2),
                "curve": curve,
                "P": P,
            }
    raise RuntimeError("Failed to find 22-bit general prime-order curve")


def canon_negation(P, p: int):
    if P is None:
        return None, None, 1
    x, y = P
    ny = p - y if y != 0 else 0
    if y <= ny:
        return x, (x, y), 1
    return x, (x, ny), -1


def run_trial(spec: dict, M: int, trial_seed: int):
    """
    Run one shared-table 22-bit negation-quotient trial:
      - Large random jump calibration: L = 128 uniform random scalars s_i in [1, r-1], R_i = [s_i]P.
      - Shared table of exact size D = round(sqrt(M * N)) distinct classes built via restarted
        quotient walks (exact build_steps == D: initial walk start counts as 1 step; each walk
        transition counts as 1 step, and a collision immediately restarts into a fresh class).
      - M independent targets Q_j = [k_true]P solved via restarted quotient walks capped at
        4 * sqrt(N) steps per attempt, with exact sign-consistent W = [u]P + [sQ]Q tracking and
        100% [k]P == Q verification.
    """
    rng = random.Random(trial_seed)
    curve = spec["curve"]
    P = spec["P"]
    p = spec["p"]
    r = spec["r"]
    N = spec["N"]

    D = max(1, round(math.sqrt(M * N)))
    walk_cap = max(64, round(4.0 * math.sqrt(N)))
    L = L_BRANCHES
    steps_tbl = []
    for _ in range(L):
        s = rng.randrange(1, r)
        steps_tbl.append((s, curve.mul(s, P)))
    salt = rng.getrandbits(64)

    def branch_idx(key: int) -> int:
        h = ((key ^ salt) * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        return (h ^ (h >> 32)) % L

    # Phase 1: Build shared table of D distinct negation classes
    ops_start_build = curve.add_ops
    table = {}
    build_steps = 0
    build_restarts = 0
    build_collisions = 0

    while len(table) < D:
        a_cur = rng.randrange(1, r)
        W = curve.mul(a_cur, P)
        build_restarts += 1
        key, W, sgn = canon_negation(W, p)
        if key is None:
            continue
        if sgn == -1:
            a_cur = (-a_cur) % r
        if key in table:
            build_collisions += 1
            continue
        if len(table) == 0:
            build_steps += 1  # count initial table seed step so net build_steps == D
        table[key] = a_cur

        w_len = 0
        while len(table) < D and w_len < walk_cap:
            s_i, R_i = steps_tbl[branch_idx(key)]
            W_next = curve.add(W, R_i)
            a_next = (a_cur + s_i) % r
            build_steps += 1
            w_len += 1
            if W_next is None:
                break
            k_next, W_can, sgn = canon_negation(W_next, p)
            if sgn == -1:
                a_next = (-a_next) % r
            if k_next in table:
                build_collisions += 1
                break
            table[k_next] = a_next
            key, W, a_cur = k_next, W_can, a_next

    assert len(table) == D
    assert build_steps == D, f"Expected build_steps == D ({D}), got {build_steps}"
    build_group_ops = curve.add_ops - ops_start_build

    # Phase 2: Solve M random targets against the shared table
    search_steps = 0
    search_group_ops = 0
    target_restarts = 0
    cap_hits = 0
    verified_solves = 0

    for _ in range(M):
        k_true = rng.randrange(1, r)
        Q = curve.mul(k_true, P)
        ops_start_t = curve.add_ops
        t_steps = 0
        solved_k = None

        while solved_k is None:
            u_cur = rng.randrange(1, r)
            sQ = 1
            W = curve.add(curve.mul(u_cur, P), Q)
            target_restarts += 1
            if W is None:
                cand = (-u_cur) % r
                if curve.mul(cand, P) == Q:
                    solved_k = cand
                    break
                continue
            key, W, sgn = canon_negation(W, p)
            if sgn == -1:
                u_cur = (-u_cur) % r
                sQ = -sQ

            seen = set()
            w_len = 0
            while True:
                if key in table:
                    a_tab = table[key]
                    c1 = ((a_tab - u_cur) * sQ) % r
                    c2 = ((-a_tab - u_cur) * sQ) % r
                    if curve.mul(c1, P) == Q:
                        solved_k = c1
                    elif curve.mul(c2, P) == Q:
                        solved_k = c2
                    assert solved_k is not None, "Exact two-candidate relation failed"
                    break

                if key in seen:
                    break
                if w_len >= walk_cap:
                    cap_hits += 1
                    break
                seen.add(key)

                s_i, R_i = steps_tbl[branch_idx(key)]
                W_next = curve.add(W, R_i)
                u_next = (u_cur + s_i) % r
                t_steps += 1
                w_len += 1
                if W_next is None:
                    cand = ((-u_next) * sQ) % r
                    if curve.mul(cand, P) == Q:
                        solved_k = cand
                    break
                k_next, W_can, sgn = canon_negation(W_next, p)
                if sgn == -1:
                    u_next = (-u_next) % r
                    sQ = -sQ
                key, W, u_cur = k_next, W_can, u_next

        ops_end_t = curve.add_ops
        assert curve.mul(solved_k, P) == Q and solved_k == k_true
        verified_solves += 1
        search_steps += t_steps
        search_group_ops += (ops_end_t - ops_start_t)

    total_steps = build_steps + search_steps
    total_group_ops = build_group_ops + search_group_ops
    model = 2.0 * math.sqrt(M * N)
    return {
        "M": M,
        "D": D,
        "build_steps": build_steps,
        "build_collisions": build_collisions,
        "search_steps": search_steps,
        "total_steps": total_steps,
        "per_target_steps": total_steps / M,
        "total_group_ops_incl_restarts": total_group_ops,
        "per_target_group_ops_incl_restarts": total_group_ops / M,
        "model_2sqrtMN": model,
        "ratio_to_model": total_steps / model,
        "ratio_incl_restarts_to_model": total_group_ops / model,
        "build_restarts": build_restarts,
        "target_restarts": target_restarts,
        "cap_hits": cap_hits,
        "verified_solves": verified_solves,
    }


def main():
    t0 = time.perf_counter()
    spec = find_general_22bit_prime_order_curve(SEED)
    t_curve = time.perf_counter() - t0

    cells = {}
    total_verified = 0
    total_targets = 0
    all_build_eq_D = True
    all_ratios_in_band = True

    for m_idx, M in enumerate(M_VALUES):
        trials = []
        for t in range(TRIALS):
            res = run_trial(spec, M, SEED + 100000 + 10000 * m_idx + t)
            trials.append(res)
            total_verified += res["verified_solves"]
            total_targets += M
            if res["build_steps"] != res["D"]:
                all_build_eq_D = False

        totals = [x["total_steps"] for x in trials]
        per_t = [x["per_target_steps"] for x in trials]
        ratios = [x["ratio_to_model"] for x in trials]
        tot_ops = [x["total_group_ops_incl_restarts"] for x in trials]
        ratios_ops = [x["ratio_incl_restarts_to_model"] for x in trials]

        mean_total = statistics.mean(totals)
        mean_per_t = statistics.mean(per_t)
        mean_ratio = statistics.mean(ratios)
        se_ratio = statistics.stdev(ratios) / math.sqrt(len(ratios))
        if not (0.9 <= mean_ratio <= 1.5):
            all_ratios_in_band = False

        s01089_per_t = S01089_G6_22B["single_solve_steps"] * S01089_G6_22B["per_target_over_single"][M]
        cells[M] = {
            "M": M,
            "trials": TRIALS,
            "D": trials[0]["D"],
            "build_steps_exact": trials[0]["build_steps"],
            "build_equals_D": all(x["build_steps"] == x["D"] for x in trials),
            "mean_build_collisions": round(statistics.mean(x["build_collisions"] for x in trials), 2),
            "model_2sqrtMN": round(trials[0]["model_2sqrtMN"], 2),
            "mean_search_steps": round(statistics.mean(x["search_steps"] for x in trials), 2),
            "mean_total_steps": round(mean_total, 2),
            "sd_total_steps": round(statistics.stdev(totals), 2),
            "mean_per_target_steps": round(mean_per_t, 2),
            "sd_per_target_steps": round(statistics.stdev(per_t), 2),
            "mean_ratio_to_2sqrtMN": round(mean_ratio, 4),
            "se_ratio_to_2sqrtMN": round(se_ratio, 4),
            "ci95_ratio_to_2sqrtMN": [
                round(mean_ratio - 1.96 * se_ratio, 4),
                round(mean_ratio + 1.96 * se_ratio, 4),
            ],
            "in_09_15_band": (0.9 <= mean_ratio <= 1.5),
            "mean_total_group_ops_incl_restarts": round(statistics.mean(tot_ops), 2),
            "mean_ratio_incl_restarts_to_2sqrtMN": round(statistics.mean(ratios_ops), 4),
            "s01089_22b_g6_per_target": round(s01089_per_t, 2),
            "neg_over_s01089_22b_g6": round(mean_per_t / s01089_per_t, 4),
            "pred_sqrt_N_ratio_vs_s01089": round(math.sqrt(spec["N"] / S01089_G6_22B["N_G6"]), 4),
            "s01123_20b_neg_ratio": S01123_NEG_20B["ratios_M_1_4_16"][M],
            "mean_target_restarts_per_target": round(
                statistics.mean(x["target_restarts"] for x in trials) / M, 2
            ),
            "total_cap_hits": sum(x["cap_hits"] for x in trials),
            "success_rate": round(sum(x["verified_solves"] for x in trials) / (M * TRIALS), 4),
            "verified_solves": sum(x["verified_solves"] for x in trials),
            "total_targets": M * TRIALS,
        }

    xs = [math.log(M) for M in M_VALUES]
    ys = [math.log(cells[M]["mean_total_steps"]) for M in M_VALUES]
    xbar, ybar = statistics.mean(xs), statistics.mean(ys)
    slope = sum((x - xbar) * (y - ybar) for x, y in zip(xs, ys)) / sum((x - xbar) ** 2 for x in xs)

    single_cost = cells[1]["mean_per_target_steps"]
    for M in M_VALUES:
        cells[M]["per_target_over_single"] = round(cells[M]["mean_per_target_steps"] / single_cost, 4)

    elapsed = time.perf_counter() - t0
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_rss_mb = ru / (1024.0 * 1024.0) if sys.platform == "darwin" else ru / 1024.0

    all_verified = (total_verified == total_targets)
    assert all_verified and all_build_eq_D and spec["r"] > 2000000

    summary = {
        "ok": True,
        "seed": SEED,
        "bits": 22,
        "L_branches": L_BRANCHES,
        "trials_per_cell": TRIALS,
        "M_values": list(M_VALUES),
        "elapsed_s": round(elapsed, 3),
        "curve_build_s": round(t_curve, 3),
        "peak_rss_mb": round(peak_rss_mb, 2),
        "all_verified": all_verified,
        "all_build_eq_D": all_build_eq_D,
        "all_ratios_in_band": all_ratios_in_band,
        "total_solves_verified": total_verified,
        "curve": {
            "p": spec["p"],
            "a": spec["a"],
            "b": spec["b"],
            "j_invariant": spec["j_invariant"],
            "r": spec["r"],
            "h": spec["h"],
            "N": spec["N"],
            "sqrt_N": spec["sqrt_N"],
            "P": list(spec["P"]),
        },
        "log_log_M_exponent": round(slope, 4),
        "cells": cells,
        "s01123_20b_reference": S01123_NEG_20B,
        "s01089_22b_g6_reference": S01089_G6_22B,
    }
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

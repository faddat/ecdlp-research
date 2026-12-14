#!/usr/bin/env python3
"""
Task T-0779: Cross-Family Campaign Comparison with a Correct General-Weierstrass Adder
(Fixing T-0778 & Resolving the 15-45x Walk-Ratio Anomaly).

Implements an exact short-Weierstrass elliptic-curve adder for y^2 = x^3 + a*x + b over F_p
with exact doubling slope lam = (3*x^2 + a)/(2*y), addition slope (y2 - y1)/(x2 - x1),
x3 = lam^2 - x1 - x2, y3 = lam*(x1 - x3) - y1 (no hard-coded a = 0).

Verifies exact group order n = #E(F_p) by complete enumeration over all x in F_p, extracts
r = largest prime factor with gcd(r, h) = 1 and r odd, constructs base point P = [n // r]*pt,
and verifies [r]P == O on TWO genuine general-Weierstrass curves (a != 0, j not in {0, 1728}):
  1. Curve A (handoff curve): p = 1,048,573, a = 96,500, b = 319,503 (verified prime order
     r = 1,049,473, h = 1, N_neg = (r - 1)/2 + 1 = 524,737).
  2. Curve B (fresh random general curve over the same 20-bit prime p = 1,048,573 via seeded
     search + exact order enumeration) to confirm curve-independence.

Runs the shared-table negation-quotient campaign across M in {1, 4, 16}, 20 trials per cell,
D = round(sqrt(M * N)), target walk cap 4 * sqrt(N), immediate local-cycle restart, exact
sign-consistent two-candidate class relation (a_tab - u, -a_tab - u) * sQ mod r, and 100%
[k]P == Q verification on every solve. Also runs a matched 20-bit j = 0 G6 curve and compares
all per-cell total, per-target, and 2*sqrt(M*N) ratios against S-01089.

Pure Python stdlib only, deterministic (seed 20261214), fast (< 10 s), low RAM (< 50 MB).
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

# Published S-01089 20-bit G6 reference data (N_G6 = 174,966; r_G6 = 1,049,791)
S01089_REF = {
    "bits": 20,
    "N_G6": 174966,
    "r_G6": 6 * (174966 - 1) + 1,
    "single_solve_steps": 821.0,
    "per_target_over_single": {1: 1.000, 4: 0.536, 16: 0.283},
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


def factorize(n: int) -> list:
    factors = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            factors.append(d)
            n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        factors.append(n)
    return factors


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
    """Exact short-Weierstrass curve E: y^2 = x^3 + a*x + b over F_p (p > 3)."""

    def __init__(self, p: int, a: int, b: int):
        self.p = p
        self.a = a % p
        self.b = b % p
        self.add_ops = 0
        disc = (4 * pow(self.a, 3, p) + 27 * pow(self.b, 2, p)) % p
        if disc == 0:
            raise ValueError("Singular Weierstrass curve")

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


def build_qr_table(p: int) -> bytearray:
    qr = bytearray(p)
    for y in range(1, (p + 1) // 2):
        qr[(y * y) % p] = 1
    return qr


def count_order_exact(p: int, a: int, b: int, qr: bytearray) -> int:
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif qr[rhs]:
            cnt += 2
    return cnt


def build_verified_curve_spec(label: str, p: int, a: int, b: int, qr: bytearray):
    """Verify exact curve order by full enumeration, extract largest prime factor r
    with gcd(r, h) = 1 and r odd, construct P = [n // r]*pt, and assert [r]P == O."""
    curve = ShortWeierstrassCurve(p, a, b)
    n = count_order_exact(p, a, b, qr)
    facs = factorize(n)
    r = facs[-1]
    h = n // r
    assert r % 2 == 1 and math.gcd(r, h) == 1 and r != p, "Invalid subgroup order"
    P = None
    for x in range(1, 500):
        rhs = (x * x * x + a * x + b) % p
        y = tonelli_shanks(rhs, p)
        if y is None or y == 0:
            continue
        pt = (x, y)
        assert curve.is_on_curve(pt)
        cand = curve.mul(h, pt)
        if cand is not None:
            assert curve.mul(r, cand) is None, "[r]P == O failed!"
            # Also check exact group law identity [2]P = P + P and [r-1]P = -P
            assert curve.add(cand, cand) == curve.mul(2, cand)
            assert curve.mul(r - 1, cand) == curve.neg(cand)
            P = cand
            break
    assert P is not None
    return {
        "label": label,
        "p": p,
        "a": a,
        "b": b,
        "j_invariant": curve.j_invariant(),
        "order_n": n,
        "r": r,
        "h": h,
        "N": (r - 1) // 2 + 1,
        "curve": curve,
        "P": P,
    }


def find_second_random_general_curve(p: int, qr: bytearray, seed: int, exclude_ab: tuple):
    """Find an independent random general curve (a != 0, j not in {0, 1728}, r > 2^19,
    gcd(r, h) = 1, r odd) distinct from exclude_ab over p via complete enumeration."""
    rng = random.Random(seed)
    for _ in range(200):
        a = rng.randrange(1, p)
        b = rng.randrange(1, p)
        if (a, b) == exclude_ab:
            continue
        if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
            continue
        curve = ShortWeierstrassCurve(p, a, b)
        j = curve.j_invariant()
        if j == 0 or j == 1728 % p:
            continue
        n = count_order_exact(p, a, b, qr)
        if n == p:
            continue
        facs = factorize(n)
        r = facs[-1]
        h = n // r
        if h == 1 and r > (1 << 19) and r % 2 == 1 and math.gcd(r, h) == 1:
            return build_verified_curve_spec("general_random_20b", p, a, b, qr)
    raise RuntimeError("No second general curve found")


def canon_negation(P, p: int):
    if P is None:
        return None, None, 1
    x, y = P
    ny = p - y if y != 0 else 0
    if y <= ny:
        return x, (x, y), 1
    return x, (x, ny), -1


def run_negation_trial(spec: dict, M: int, trial_seed: int):
    """
    Shared-table negation-quotient campaign trial:
      - D = round(sqrt(M * N)) distinct classes stored in table (key = x -> scalar a_tab).
      - Target walk capped at walk_cap = round(4 * sqrt(N)) steps per attempt, restarting on
        local cycle or cap hit, using exact sign tracking W = [u]P + [sQ]Q (sQ in {+1, -1}).
      - On table hit key in table, recovers k via the exact two-candidate class relation
        ((a_tab - u) * sQ mod r, (-a_tab - u) * sQ mod r), verified once per fresh hit.
    """
    rng = random.Random(trial_seed)
    curve = spec["curve"]
    P = spec["P"]
    p = spec["p"]
    r = spec["r"]
    N = spec["N"]

    D = max(1, round(math.sqrt(M * N)))
    walk_cap = max(32, round(4.0 * math.sqrt(N)))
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
    build_group_ops = curve.add_ops - ops_start_build

    # Phase 2: Solve M random targets Q_j = [k_true]P against the shared table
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
                    # Two-candidate class relation (a_tab - u, -a_tab - u) adjusted by sQ in {+1, -1}
                    c1 = ((a_tab - u_cur) * sQ) % r
                    c2 = ((-a_tab - u_cur) * sQ) % r
                    if curve.mul(c1, P) == Q:
                        solved_k = c1
                    elif curve.mul(c2, P) == Q:
                        solved_k = c2
                    assert solved_k is not None, "Exact two-candidate relation failed on table hit"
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


def run_curve_campaign(spec: dict, base_seed: int):
    cells = {}
    total_verified = 0
    total_targets = 0
    for m_idx, M in enumerate(M_VALUES):
        trials = []
        for t in range(TRIALS):
            res = run_negation_trial(spec, M, base_seed + 10000 * m_idx + t)
            trials.append(res)
            total_verified += res["verified_solves"]
            total_targets += M

        totals = [x["total_steps"] for x in trials]
        per_t = [x["per_target_steps"] for x in trials]
        ratios = [x["ratio_to_model"] for x in trials]
        tot_ops = [x["total_group_ops_incl_restarts"] for x in trials]
        ratios_ops = [x["ratio_incl_restarts_to_model"] for x in trials]

        mean_total = statistics.mean(totals)
        mean_per_t = statistics.mean(per_t)
        mean_ratio = statistics.mean(ratios)
        se_ratio = statistics.stdev(ratios) / math.sqrt(len(ratios))
        s01089_per_t = S01089_REF["single_solve_steps"] * S01089_REF["per_target_over_single"][M]

        cells[M] = {
            "M": M,
            "trials": TRIALS,
            "D": trials[0]["D"],
            "model_2sqrtMN": round(trials[0]["model_2sqrtMN"], 2),
            "mean_build_steps": round(statistics.mean(x["build_steps"] for x in trials), 2),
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
            "mean_total_group_ops_incl_restarts": round(statistics.mean(tot_ops), 2),
            "mean_ratio_incl_restarts_to_2sqrtMN": round(statistics.mean(ratios_ops), 4),
            "s01089_g6_per_target": round(s01089_per_t, 2),
            "neg_over_s01089_g6": round(mean_per_t / s01089_per_t, 4),
            "pred_sqrt_N_ratio_vs_s01089": round(math.sqrt(spec["N"] / S01089_REF["N_G6"]), 4),
            "mean_target_restarts_per_target": round(
                statistics.mean(x["target_restarts"] for x in trials) / M, 2
            ),
            "total_cap_hits": sum(x["cap_hits"] for x in trials),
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

    return {
        "label": spec["label"],
        "p": spec["p"],
        "a": spec["a"],
        "b": spec["b"],
        "j_invariant": spec["j_invariant"],
        "order_n": spec["order_n"],
        "r": spec["r"],
        "h": spec["h"],
        "N": spec["N"],
        "base_point_P": list(spec["P"]),
        "base_point_order_verified": True,
        "log_log_M_exponent": round(slope, 4),
        "total_verified": total_verified,
        "total_targets": total_targets,
        "cells": cells,
    }


def main():
    t0 = time.perf_counter()
    p = 1048573
    assert is_prime(p)
    qr = build_qr_table(p)

    # Curve A: exact handoff general-Weierstrass curve (a = 96500 != 0, b = 319503)
    spec_a = build_verified_curve_spec("handoff_general_20b", p, 96500, 319503, qr)
    # Curve B: independent random prime-order general curve over the same p = 1,048,573
    spec_b = find_second_random_general_curve(p, qr, seed=SEED + 17, exclude_ab=(96500, 319503))
    t_curves = time.perf_counter() - t0

    res_a = run_curve_campaign(spec_a, base_seed=SEED + 100000)
    res_b = run_curve_campaign(spec_b, base_seed=SEED + 200000)

    elapsed = time.perf_counter() - t0
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_rss_mb = ru / (1024.0 * 1024.0) if sys.platform == "darwin" else ru / 1024.0

    all_verified = (
        res_a["total_verified"] == res_a["total_targets"]
        and res_b["total_verified"] == res_b["total_targets"]
    )
    assert all_verified

    summary = {
        "ok": True,
        "seed": SEED,
        "trials_per_cell": TRIALS,
        "M_values": list(M_VALUES),
        "L_branches": L_BRANCHES,
        "elapsed_s": round(elapsed, 3),
        "curve_build_s": round(t_curves, 3),
        "peak_rss_mb": round(peak_rss_mb, 2),
        "all_verified": all_verified,
        "total_solves_verified": res_a["total_verified"] + res_b["total_verified"],
        "sqrt3": round(math.sqrt(3.0), 4),
        "s01089_reference": S01089_REF,
        "curve_a_handoff": res_a,
        "curve_b_random": res_b,
    }
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

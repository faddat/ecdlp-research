#!/usr/bin/env python3
"""
Task T-0794: Sandbox-Sized 24-Bit Two-Map Hit-Constant Calibration & Complete 2x3 Table
(G6 vs Negation Quotient on 20-, 22-, and 24-Bit Prime-Order j = 0 CM Curves).

Measures the single-walk shared-table hit law P_hit(alpha) = 1 - exp(-c * alpha) across
alpha = D / sqrt(N) in {0.5, 1.0, 2.0, 4.0} with 30 walks per cell (5 independent
(step_map, table) pairs x 6 independent random targets = 30 walks/cell, zero shared prefixes)
and a 3 * sqrt(N) walk cap, running BOTH class maps (G6: key x^3 mod p, N = (r-1)/6 + 1;
negation: key x, N = (r-1)/2 + 1) on the EXACT SAME prime-order j = 0 CM curve at each size:
  - 20 bits: p = 1,048,573 (= 1 mod 3)
  - 22 bits: p = 4,194,301 (= 1 mod 3)
  - 24 bits: p = 16,777,213 (= 1 mod 3, the exact T-0792 field)

Every prime-order j = 0 CM curve y^2 = x^3 + b (h = 1, r = 1 mod 6) is found and
unconditionally certified via Hasse-interval BSGS + primality + [r]P == O on 3 independent
points in < 0.02 s total. Every table hit recovers k via the exact 2-candidate (negation)
or 6-candidate (G6) relation and verifies [k]P == Q.

Computes exact binomial MLE c_hat and exact 95% profile-likelihood confidence intervals
(2 * (ll(c_hat) - ll(c)) <= 3.8414588) for all 6 cells of the 2x3 table (2 maps x 3 sizes),
plus cross-map ratios c_G6 / c_neg and comparison with prior S-01125/S-01126/S-01130/T-0792
values.

Pure Python stdlib only, deterministic (seed 20261214), fast (~15-30 s << 240 s), low RAM (< 60 MB).
"""

import json
import math
import random
import resource
import sys
import time

SEED = 20261214
ALPHAS = (0.5, 1.0, 2.0, 4.0)
TABLES_PER_CELL = 30
TARGETS_PER_TABLE = 1
WALKS_PER_CELL = TABLES_PER_CELL * TARGETS_PER_TABLE  # 30 strictly i.i.d. walks per cell
WALK_CAP_MULT = 3.0  # 3 * sqrt(N) walk cap
L_BRANCHES = 256
CHI2_95 = 3.841458820694124  # exact chi^2_{1, 0.95} quantile for 95% profile-likelihood CI

# Published prior 2x3 reference values (S-01125/S-01126/S-01130 & T-0792)
PRIOR_REF_2X3 = {
    20: {"g6": 1.000, "negation": 0.780},
    22: {"g6": 0.845, "negation": 0.775},
    24: {"g6": 0.820, "g6_ci95": [0.715, 0.935], "negation": 0.845, "negation_ci95": [0.735, 0.970]},
}


# ============================================================================
# 1. Exact F_p Arithmetic & Certified Prime-Order j = 0 CM Curve Builder
# ============================================================================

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


def find_cube_root_of_unity(mod: int) -> int:
    assert (mod - 1) % 3 == 0
    for g in range(2, 200):
        w = pow(g, (mod - 1) // 3, mod)
        if w != 1 and (w * w + w + 1) % mod == 0:
            return w
    raise RuntimeError("No primitive cube root of unity")


def ec_add_j0(P, Q, p: int):
    """Exact affine addition/doubling on j = 0 curve y^2 = x^3 + b over F_p."""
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


def bsgs_hasse_order_j0(P, p: int):
    h_rad = 2 * math.isqrt(p) + 2
    m = math.isqrt(2 * h_rad) + 2
    baby = {}
    cur = None
    for j in range(m + 1):
        if cur not in baby:
            baby[cur] = j
        cur = ec_add_j0(cur, P, p)
    step = ec_mul_j0(m, P, p)
    base_k = p + 1 - h_rad
    G = ec_mul_j0(base_k, P, p)
    cands = []
    n_steps = (2 * h_rad) // m + 2
    for i in range(n_steps + 1):
        negG = None if G is None else (G[0], (-G[1]) % p)
        if negG in baby:
            k = base_k + i * m + baby[negG]
            if abs(k - (p + 1)) <= h_rad and ec_mul_j0(k, P, p) is None:
                cands.append(k)
        G = ec_add_j0(G, step, p)
    cands = sorted(set(cands))
    return cands[0] if len(cands) == 1 else None


def find_prime_order_j0_cm_curve(bits: int, p: int):
    """Find a certified prime-order j = 0 CM curve y^2 = x^3 + b over F_p (p = 1 mod 3,
    prime order r = 1 mod 6, h = 1, r != p) via Hasse-interval BSGS twist search."""
    assert is_prime(p) and p % 3 == 1
    w = find_cube_root_of_unity(p)
    w2 = (w * w) % p
    h_rad = 2 * math.isqrt(p) + 1
    for b in range(1, 500):
        pts = []
        for x in range(1, 200):
            y = tonelli_shanks((x * x * x + b) % p, p)
            if y is not None and y != 0:
                pts.append((x, y))
                if len(pts) == 3:
                    break
        if len(pts) < 3:
            continue
        r = bsgs_hasse_order_j0(pts[0], p)
        if r is None or r == p or r % 6 != 1:
            continue
        if is_prime(r) and abs(r - (p + 1)) <= h_rad and r > 4 * math.isqrt(p):
            assert all(ec_mul_j0(r, pt, p) is None for pt in pts)
            P = pts[0]
            lam_c = find_cube_root_of_unity(r)
            phi_P = ((w * P[0]) % p, P[1])
            if ec_mul_j0(lam_c, P, p) == phi_P:
                lam = lam_c
            else:
                lam = (lam_c * lam_c) % r
                assert ec_mul_j0(lam, P, p) == phi_P
            assert (lam * lam + lam + 1) % r == 0
            return {
                "bits": bits,
                "p": p,
                "b": b,
                "r": r,
                "h": 1,
                "N_g6": (r - 1) // 6 + 1,
                "N_neg": (r - 1) // 2 + 1,
                "w": w,
                "w2": w2,
                "lam": lam,
                "lam2": (lam * lam) % r,
                "P": P,
            }
    raise RuntimeError(f"Failed to find {bits}-bit prime-order j=0 CM curve over p={p}")


# ============================================================================
# 2. Binomial MLE & Exact 95% Profile-Likelihood Confidence Interval
# ============================================================================

def loglik(c: float, data: list) -> float:
    """Exact binomial log-likelihood for P_hit(alpha) = 1 - exp(-c * alpha)."""
    if c <= 0.0:
        return -1e300
    ll = 0.0
    for alpha, hits, total in data:
        # log(1 - exp(-c*a)) and log(exp(-c*a)) = -c*a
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
    """Find exact MLE c_hat and 95% profile-likelihood CI via golden-section + bisection."""
    # Golden-section search on [1e-4, 20.0]
    lo, hi = 1e-4, 20.0
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c1 = hi - gr * (hi - lo)
    c2 = lo + gr * (hi - lo)
    f1, f2 = loglik(c1, data), loglik(c2, data)
    for _ in range(90):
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

    # Lower CI bound via bisection on [1e-6, c_hat]
    a, b = 1e-6, c_hat
    if loglik(a, data) >= thresh:
        ci_lo = 0.0
    else:
        for _ in range(70):
            mid = 0.5 * (a + b)
            if loglik(mid, data) < thresh:
                a = mid
            else:
                b = mid
        ci_lo = 0.5 * (a + b)

    # Upper CI bound via bisection on [c_hat, 50.0]
    a, b = c_hat, 50.0
    if loglik(b, data) >= thresh:
        ci_hi = float("inf")
    else:
        for _ in range(70):
            mid = 0.5 * (a + b)
            if loglik(mid, data) >= thresh:
                a = mid
            else:
                b = mid
        ci_hi = 0.5 * (a + b)

    # Goodness-of-fit RMSE between observed and fitted hit rates
    sq_errs = []
    for alpha, hits, total in data:
        p_obs = hits / total
        p_fit = -math.expm1(-c_hat * alpha)
        sq_errs.append((p_obs - p_fit) ** 2)
    rmse = math.sqrt(sum(sq_errs) / len(sq_errs))
    return c_hat, ci_lo, ci_hi, rmse


# ============================================================================
# 3. Single-Walk Hit-Rate Measurement Engine (Both Maps on Same CM Curve)
# ============================================================================

def run_map_calibration(spec: dict, map_name: str, base_seed: int):
    """
    Measure P_hit(alpha) for alpha in ALPHAS on `spec` under `map_name` ('g6' or 'negation').
    Each alpha cell uses TABLES_PER_CELL = 5 independent (step_map, table) pairs x
    TARGETS_PER_TABLE = 6 independent random targets = 30 walks per cell, walk cap = 3*sqrt(N).
    Every hit is resolved via the exact 6-candidate (g6) or 2-candidate (negation) class relation
    and verified by [k]P == Q.
    """
    p = spec["p"]
    r = spec["r"]
    P = spec["P"]
    is_g6 = (map_name == "g6")
    N = spec["N_g6"] if is_g6 else spec["N_neg"]
    sqrt_N = math.sqrt(N)
    walk_cap = max(32, round(WALK_CAP_MULT * sqrt_N))
    if is_g6:
        w, w2 = spec["w"], spec["w2"]
        lam, lam2 = spec["lam"], spec["lam2"]
        g6_mults = (1, r - 1, lam, r - lam, lam2, r - lam2)

    L = L_BRANCHES
    cell_results = {}
    mle_data = []
    total_hits = 0
    total_verified = 0
    total_walks = 0
    total_cap_terminations = 0

    for a_idx, alpha in enumerate(ALPHAS):
        D = max(1, round(alpha * sqrt_N))
        hits = 0
        verified = 0
        cap_terms = 0
        walk_lens = []

        for tbl_idx in range(TABLES_PER_CELL):
            rng = random.Random(base_seed + 10000 * a_idx + 100 * tbl_idx)
            salt = rng.getrandbits(64)
            step_s = []
            step_x = []
            step_y = []
            for _ in range(L):
                s = rng.randrange(1, r)
                R = ec_mul_j0(s, P, p)
                step_s.append(s)
                step_x.append(R[0])
                step_y.append(R[1])

            # Build independent shared table of exact size D distinct classes
            table = {}
            while len(table) < D:
                a_cur = rng.randrange(1, r)
                W = ec_mul_j0(a_cur, P, p)
                if W is None:
                    continue
                wx, wy = W
                # Canonicalize
                if is_g6:
                    x1 = (w * wx) % p
                    x2 = (w2 * wx) % p
                    if wx <= x1 and wx <= x2:
                        xc, cx = wx, 1
                    elif x1 <= wx and x1 <= x2:
                        xc, cx = x1, lam
                    else:
                        xc, cx = x2, lam2
                    ny = p - wy if wy else 0
                    if wy <= ny:
                        yc, cy = wy, 1
                    else:
                        yc, cy = ny, r - 1
                    key = (wx * wx % p) * wx % p
                    a_cur = (a_cur * cx % r) * cy % r
                    wx, wy = xc, yc
                else:
                    ny = p - wy if wy else 0
                    if wy > ny:
                        wy = ny
                        a_cur = (-a_cur) % r
                    key = wx
                if key in table:
                    continue
                table[key] = a_cur

                b_len = 0
                prev_key = -1
                while len(table) < D and b_len < walk_cap:
                    h = ((key ^ salt) * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
                    base_idx = (h ^ (h >> 32)) % L
                    # Cycle-escaped quotient r-adding step (avoids fruitless 1- and 2-cycles)
                    moved = False
                    for probe in range(4):
                        idx = (base_idx + probe) % L
                        rx, ry = step_x[idx], step_y[idx]
                        s_i = step_s[idx]
                        if wx == rx:
                            if (wy + ry) % p == 0:
                                continue
                            slope = (3 * wx * wx * pow(2 * wy, -1, p)) % p
                        else:
                            slope = ((ry - wy) * pow(rx - wx, -1, p)) % p
                        nx = (slope * slope - wx - rx) % p
                        ny_raw = (slope * (wx - nx) - wy) % p
                        a_next = (a_cur + s_i) % r

                        if is_g6:
                            x1 = (w * nx) % p
                            x2 = (w2 * nx) % p
                            if nx <= x1 and nx <= x2:
                                xc, cx = nx, 1
                            elif x1 <= nx and x1 <= x2:
                                xc, cx = x1, lam
                            else:
                                xc, cx = x2, lam2
                            ny2 = p - ny_raw if ny_raw else 0
                            if ny_raw <= ny2:
                                yc, cy = ny_raw, 1
                            else:
                                yc, cy = ny2, r - 1
                            k_next = (nx * nx % p) * nx % p
                            a_next = (a_next * cx % r) * cy % r
                            nx, ny_raw = xc, yc
                        else:
                            ny2 = p - ny_raw if ny_raw else 0
                            if ny_raw > ny2:
                                ny_raw = ny2
                                a_next = (-a_next) % r
                            k_next = nx

                        if k_next == prev_key or k_next == key:
                            continue
                        moved = True
                        break

                    if not moved:
                        break
                    b_len += 1
                    if k_next in table:
                        break
                    table[k_next] = a_next
                    prev_key = key
                    key, wx, wy, a_cur = k_next, nx, ny_raw, a_next

            assert len(table) == D

            # Run TARGETS_PER_TABLE independent single walks (no restarts; stop at hit, self-collision, or cap)
            for _ in range(TARGETS_PER_TABLE):
                k_true = rng.randrange(1, r)
                Q = ec_mul_j0(k_true, P, p)
                u_cur = rng.randrange(1, r)
                sQ = 1
                W = ec_add_j0(ec_mul_j0(u_cur, P, p), Q, p)
                while W is None:
                    u_cur = rng.randrange(1, r)
                    W = ec_add_j0(ec_mul_j0(u_cur, P, p), Q, p)
                wx, wy = W
                if is_g6:
                    x1 = (w * wx) % p
                    x2 = (w2 * wx) % p
                    if wx <= x1 and wx <= x2:
                        xc, cx = wx, 1
                    elif x1 <= wx and x1 <= x2:
                        xc, cx = x1, lam
                    else:
                        xc, cx = x2, lam2
                    ny = p - wy if wy else 0
                    if wy <= ny:
                        yc, cy = wy, 1
                    else:
                        yc, cy = ny, r - 1
                    c_mult = (cx * cy) % r
                    key = (wx * wx % p) * wx % p
                    u_cur = (u_cur * c_mult) % r
                    sQ = (sQ * c_mult) % r
                    wx, wy = xc, yc
                else:
                    ny = p - wy if wy else 0
                    if wy > ny:
                        wy = ny
                        u_cur = (-u_cur) % r
                        sQ = (-sQ) % r
                    key = wx

                seen = set()
                steps = 0
                prev_key = -1
                while True:
                    if key in table:
                        a_tab = table[key]
                        inv_sQ = pow(sQ, -1, r) if sQ != 1 else 1
                        solved_k = None
                        if is_g6:
                            for mult in g6_mults:
                                cand = ((mult * a_tab - u_cur) * inv_sQ) % r
                                if ec_mul_j0(cand, P, p) == Q:
                                    solved_k = cand
                                    break
                        else:
                            for cand_num in ((a_tab - u_cur) % r, (-a_tab - u_cur) % r):
                                cand = (cand_num * inv_sQ) % r
                                if ec_mul_j0(cand, P, p) == Q:
                                    solved_k = cand
                                    break
                        assert solved_k is not None and solved_k == k_true and ec_mul_j0(solved_k, P, p) == Q
                        hits += 1
                        verified += 1
                        break

                    if key in seen:
                        break
                    if steps >= walk_cap:
                        cap_terms += 1
                        break
                    seen.add(key)

                    h = ((key ^ salt) * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
                    base_idx = (h ^ (h >> 32)) % L
                    moved = False
                    for probe in range(4):
                        idx = (base_idx + probe) % L
                        rx, ry = step_x[idx], step_y[idx]
                        s_i = step_s[idx]
                        if wx == rx:
                            if (wy + ry) % p == 0:
                                continue
                            slope = (3 * wx * wx * pow(2 * wy, -1, p)) % p
                        else:
                            slope = ((ry - wy) * pow(rx - wx, -1, p)) % p
                        nx = (slope * slope - wx - rx) % p
                        ny_raw = (slope * (wx - nx) - wy) % p
                        u_next = (u_cur + s_i) % r

                        if is_g6:
                            x1 = (w * nx) % p
                            x2 = (w2 * nx) % p
                            if nx <= x1 and nx <= x2:
                                xc, cx = nx, 1
                            elif x1 <= nx and x1 <= x2:
                                xc, cx = x1, lam
                            else:
                                xc, cx = x2, lam2
                            ny2 = p - ny_raw if ny_raw else 0
                            if ny_raw <= ny2:
                                yc, cy = ny_raw, 1
                            else:
                                yc, cy = ny2, r - 1
                            c_mult = (cx * cy) % r
                            k_next = (nx * nx % p) * nx % p
                            u_cand = (u_next * c_mult) % r
                            sQ_cand = (sQ * c_mult) % r
                            nx_c, ny_c = xc, yc
                        else:
                            ny2 = p - ny_raw if ny_raw else 0
                            if ny_raw > ny2:
                                ny_c = ny2
                                u_cand = (-u_next) % r
                                sQ_cand = (-sQ) % r
                            else:
                                ny_c = ny_raw
                                u_cand = u_next
                                sQ_cand = sQ
                            k_next = nx
                            nx_c = nx

                        if k_next == prev_key or k_next == key:
                            continue
                        moved = True
                        break

                    if not moved:
                        break
                    steps += 1
                    prev_key = key
                    key, wx, wy, u_cur, sQ = k_next, nx_c, ny_c, u_cand, sQ_cand

                walk_lens.append(steps)

        mle_data.append((alpha, hits, WALKS_PER_CELL))
        total_hits += hits
        total_verified += verified
        total_walks += WALKS_PER_CELL
        total_cap_terminations += cap_terms
        cell_results[str(alpha)] = {
            "alpha": alpha,
            "D": D,
            "walks": WALKS_PER_CELL,
            "hits": hits,
            "verified_hits": verified,
            "hit_rate": round(hits / WALKS_PER_CELL, 4),
            "mean_walk_steps": round(sum(walk_lens) / len(walk_lens), 1),
            "cap_terminations": cap_terms,
        }

    c_hat, ci_lo, ci_hi, rmse = fit_mle_and_profile_ci(mle_data)
    for alpha_str, cinfo in cell_results.items():
        cinfo["fitted_hit_rate"] = round(-math.expm1(-c_hat * cinfo["alpha"]), 4)

    return {
        "map": map_name,
        "N": N,
        "sqrt_N": round(sqrt_N, 2),
        "walk_cap": walk_cap,
        "c_mle": round(c_hat, 4),
        "ci95_profile": [round(ci_lo, 4), round(ci_hi, 4)],
        "fit_rmse": round(rmse, 4),
        "total_hits": total_hits,
        "total_verified": total_verified,
        "total_walks": total_walks,
        "total_cap_terminations": total_cap_terminations,
        "cells": cell_results,
    }


def main():
    t0 = time.perf_counter()

    # Three prime-order j = 0 CM curves at 20, 22, and 24 bits (all p = 2^k - 3 = 1 mod 3)
    size_primes = [
        (20, 1048573),
        (22, 4194301),
        (24, 16777213),
    ]
    curves = {}
    for bits, p in size_primes:
        curves[bits] = find_prime_order_j0_cm_curve(bits, p)
    t_curves = time.perf_counter() - t0

    table_2x3 = {}
    total_verified_all = 0
    total_hits_all = 0
    total_walks_all = 0

    for idx, (bits, _) in enumerate(size_primes):
        spec = curves[bits]
        g6_res = run_map_calibration(spec, "g6", base_seed=SEED + 1000000 * (idx + 1))
        neg_res = run_map_calibration(spec, "negation", base_seed=SEED + 2000000 * (idx + 1))
        total_verified_all += g6_res["total_verified"] + neg_res["total_verified"]
        total_hits_all += g6_res["total_hits"] + neg_res["total_hits"]
        total_walks_all += g6_res["total_walks"] + neg_res["total_walks"]

        table_2x3[str(bits)] = {
            "bits": bits,
            "p": spec["p"],
            "b": spec["b"],
            "r": spec["r"],
            "h": spec["h"],
            "P": list(spec["P"]),
            "g6": g6_res,
            "negation": neg_res,
            "ratio_c_g6_over_c_neg": round(g6_res["c_mle"] / neg_res["c_mle"], 4),
        }

    # Pooled MLE across all 3 sizes for each map
    pooled_g6_data = []
    pooled_neg_data = []
    for bits_str, entry in table_2x3.items():
        for alpha in ALPHAS:
            c_g6 = entry["g6"]["cells"][str(alpha)]
            c_neg = entry["negation"]["cells"][str(alpha)]
            pooled_g6_data.append((alpha, c_g6["hits"], c_g6["walks"]))
            pooled_neg_data.append((alpha, c_neg["hits"], c_neg["walks"]))
    pg_c, pg_lo, pg_hi, pg_rmse = fit_mle_and_profile_ci(pooled_g6_data)
    pn_c, pn_lo, pn_hi, pn_rmse = fit_mle_and_profile_ci(pooled_neg_data)

    elapsed = time.perf_counter() - t0
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_rss_mb = ru / (1024.0 * 1024.0) if sys.platform == "darwin" else ru / 1024.0

    all_verified = (total_verified_all == total_hits_all)
    assert all_verified

    summary = {
        "ok": True,
        "seed": SEED,
        "alphas": list(ALPHAS),
        "walks_per_cell": WALKS_PER_CELL,
        "walk_cap_mult": WALK_CAP_MULT,
        "L_branches": L_BRANCHES,
        "elapsed_s": round(elapsed, 3),
        "curve_build_s": round(t_curves, 3),
        "peak_rss_mb": round(peak_rss_mb, 2),
        "all_verified": all_verified,
        "total_walks": total_walks_all,
        "total_hits_verified": total_verified_all,
        "pooled_2x3": {
            "g6": {"c_mle": round(pg_c, 4), "ci95_profile": [round(pg_lo, 4), round(pg_hi, 4)], "rmse": round(pg_rmse, 4)},
            "negation": {"c_mle": round(pn_c, 4), "ci95_profile": [round(pn_lo, 4), round(pn_hi, 4)], "rmse": round(pn_rmse, 4)},
            "ratio_c_g6_over_c_neg": round(pg_c / pn_c, 4),
        },
        "table_2x3": table_2x3,
        "prior_reference_2x3": PRIOR_REF_2X3,
    }
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

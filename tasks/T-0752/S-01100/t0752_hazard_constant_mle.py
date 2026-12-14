#!/usr/bin/env python3
"""
Task T-0752: Direct Maximum-Likelihood Calibration of the Shared-Table Hazard Constant c
(Negation Quotient vs G_6 Quotient at 20 and 22 Bits).

Directly tests the S-01077/T-0739 factor-6 inference (c = 0.40 general vs c = 2.36 G_6)
by measuring P_hit(alpha) = 1 - exp(-c * alpha) directly on hit counts across
alpha = D / sqrt(N) in {0.5, 1.0, 2.0, 4.0} on verified prime-order 20-bit and 22-bit
curves for both class maps:
  - Negation quotient (general ordinary curve y^2 = x^3 + ax + b, j not in {0, 1728}):
      class key = x, canonical rep = (x, min(y, p - y)), N_neg = (r - 1)/2 + 1.
  - G_6 quotient (j = 0 CM curve y^2 = x^3 + b, p = 1 mod 3, r = 1 mod 6):
      class key = x^3 mod p, canonical rep = (min(x, w*x, w^2*x), min(y, p - y)),
      N_G6 = (r - 1)/6 + 1.

Three complementary experimental arms (all using independent (step_map, table) pairs per
cell with ZERO shared table prefixes, and 100% [k]P == Q verification on every hit):
  - Arm A (Primary, cycle-escaped L = 256, restarted-walk tables):
      10 independent maps x 6 targets = 60 trials/cell (960 target walks total).
  - Arm B (Diagnostic, unescaped L = 32, restarted-walk tables):
      10 independent maps x 4 targets = 40 trials/cell (640 target walks total) to isolate
      short fruitless 2-/3-/6-cycle suppression of c.
  - Arm C (Control, cycle-escaped L = 256, uncorrelated uniform tables):
      10 independent maps x 4 targets = 40 trials/cell (640 target walks total) against
      fixed-stride arithmetic-progression tables to verify that uniform tables obey the
      identical random-mapping curve for both families (ratio ~ 1.00).

Pure Python stdlib only, deterministic, low memory (< 50 MB), fast (~5-10s).
"""

import json
import math
import random
import resource
import statistics
import sys
import time

HASH_C = 0x9E3779B97F4A7C15


# ============================================================================
# 1. Exact F_p Arithmetic & Verified Prime-Order Curve Generators (20 & 22b)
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


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def tonelli_shanks(n: int, p: int):
    n %= p
    if n == 0:
        return 0
    if legendre(n, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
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


def ec_neg(P, p: int):
    return None if P is None else (P[0], (-P[1]) % p)


def ec_mul(k: int, P, a: int, p: int):
    if k == 0 or P is None:
        return None
    if k < 0:
        P = ec_neg(P, p)
        k = -k
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def bsgs_order_candidate(P, a: int, p: int):
    """Find the unique multiple of ord(P) in the Hasse interval [p+1-2sqrt(p), p+1+2sqrt(p)]
    assuming P has large prime order r > 4*sqrt(p)."""
    h_rad = 2 * math.isqrt(p) + 2
    m = math.isqrt(2 * h_rad) + 2
    # Baby steps: [j]P for j in 0..m
    baby = {}
    cur = None
    for j in range(m + 1):
        if cur not in baby:
            baby[cur] = j
        cur = ec_add(cur, P, a, p)
    # Start at [p + 1 - h_rad]P and step by [m]P
    step = ec_mul(m, P, a, p)
    base_k = p + 1 - h_rad
    G = ec_mul(base_k, P, a, p)
    cands = []
    n_steps = (2 * h_rad) // m + 2
    for i in range(n_steps + 1):
        negG = ec_neg(G, p)
        if negG in baby:
            k_cand = base_k + i * m + baby[negG]
            if abs(k_cand - (p + 1)) <= h_rad and ec_mul(k_cand, P, a, p) is None:
                cands.append(k_cand)
        G = ec_add(G, step, a, p)
    cands = sorted(set(cands))
    return cands[0] if len(cands) == 1 else None


def find_general_prime_order_curve(bits: int, seed_offset: int = 0):
    """Find a verified prime-order ordinary curve y^2 = x^3 + ax + b (a != 0, j != 0, 1728)
    with r.bit_length() == bits."""
    lo = 1 << (bits - 1)
    hi = 1 << bits
    p = lo + 2 * (1000 + seed_offset) + 1
    while not is_prime(p):
        p += 2
    for a in range(1, 50):
        for b in range(1, 50):
            if (4 * a * a * a + 27 * b * b) % p == 0:
                continue
            # Find two points
            pts = []
            for x in range(1, 100):
                y = tonelli_shanks((x * x * x + a * x + b) % p, p)
                if y is not None and y != 0:
                    pts.append((x, y))
                    if len(pts) == 2:
                        break
            if len(pts) < 2:
                continue
            r = bsgs_order_candidate(pts[0], a, p)
            if r is not None and lo <= r < hi and is_prime(r) and r != p:
                if ec_mul(r, pts[0], a, p) is None and ec_mul(r, pts[1], a, p) is None:
                    return {
                        "family": "negation", "bits": bits, "p": p, "a": a, "b": b,
                        "r": r, "N": (r - 1) // 2 + 1, "P": pts[0],
                    }
    raise RuntimeError("No general curve found")


def cornacchia_4p(p: int):
    r0 = tonelli_shanks(p - 3, p)
    assert r0 is not None
    if r0 % 2 == 0:
        r0 = p - r0
    a, b = 2 * p, r0
    lim = math.isqrt(4 * p)
    while b > lim:
        a, b = b, a % b
    rem = 4 * p - b * b
    assert rem % 3 == 0
    B = math.isqrt(rem // 3)
    assert b * b + 3 * B * B == 4 * p
    return b, B


def find_cube_root(mod: int) -> int:
    assert (mod - 1) % 3 == 0
    for g in range(2, 1000):
        w = pow(g, (mod - 1) // 3, mod)
        if w != 1:
            assert (w * w + w + 1) % mod == 0
            return w
    raise RuntimeError("No cube root found")


def find_g6_prime_order_curve(bits: int, seed_offset: int = 0):
    """Find a verified prime-order j = 0 curve y^2 = x^3 + b (p = 1 mod 3, r = 1 mod 6)
    with r.bit_length() == bits."""
    lo = 1 << (bits - 1)
    hi = 1 << bits
    p = lo + 6 * (200 + seed_offset) + 1
    while p % 6 != 1:
        p += 1
    while True:
        if is_prime(p):
            A, B = cornacchia_4p(p)
            cands = [
                p + 1 - A, p + 1 + A,
                p + 1 - (A + 3 * B) // 2, p + 1 + (A + 3 * B) // 2,
                p + 1 - (A - 3 * B) // 2, p + 1 + (A - 3 * B) // 2,
            ]
            for r in cands:
                if lo <= r < hi and is_prime(r) and r != p and r % 6 == 1:
                    for b in range(1, 60):
                        pts = []
                        for x in range(1, 200):
                            y = tonelli_shanks((x * x * x + b) % p, p)
                            if y is not None and y != 0:
                                pts.append((x, y))
                                if len(pts) == 2:
                                    break
                        if len(pts) == 2 and ec_mul(r, pts[0], 0, p) is None and ec_mul(r, pts[1], 0, p) is None:
                            P = pts[0]
                            w = find_cube_root(p)
                            w2 = (w * w) % p
                            lam = find_cube_root(r)
                            phi_P = ((w * P[0]) % p, P[1])
                            if ec_mul(lam, P, 0, p) != phi_P:
                                lam = (lam * lam) % r
                            assert ec_mul(lam, P, 0, p) == phi_P
                            lam2 = (lam * lam) % r
                            return {
                                "family": "G6", "bits": bits, "p": p, "a": 0, "b": b,
                                "r": r, "N": (r - 1) // 6 + 1, "P": P,
                                "w": w, "w2": w2, "lam": lam, "lam2": lam2,
                            }
        p += 6


# ============================================================================
# 2. Exact Canonical Class Maps (Negation: key x; G_6: key x^3 mod p)
# ============================================================================

def build_jump_table(curve: dict, ntab: int, seed: int):
    rng = random.Random(seed)
    p, a, r, P = curve["p"], curve["a"], curve["r"], curve["P"]
    ts = [rng.randrange(1, r // 4) for _ in range(ntab)]
    tx = [0] * ntab
    ty = [0] * ntab
    for i, s in enumerate(ts):
        pt = ec_mul(s, P, a, p)
        tx[i], ty[i] = pt[0], pt[1]
    return tx, ty, ts


def canon_point(curve: dict, x: int, y: int, a_sc: int, b_sc: int):
    """Canonicalize (x, y) to its quotient-class representative and return
    `(key, xc, yc, a_new, b_new, moved)` where:
      - negation family: key = x, xc = x, yc = min(y, p - y)
      - G_6 family:      key = x^3 mod p, xc = min(x, w*x, w^2*x), yc = min(y, p - y)
    """
    p, r = curve["p"], curve["r"]
    half_p = p >> 1
    if curve["family"] == "negation":
        if y > half_p:
            yc = p - y
            a_sc = (r - a_sc) % r
            b_sc = (r - b_sc) % r
            return x, x, yc, a_sc, b_sc, True
        return x, x, y, a_sc, b_sc, False
    else:
        w, w2, lam, lam2 = curve["w"], curve["w2"], curve["lam"], curve["lam2"]
        x1 = (w * x) % p
        x2 = (w2 * x) % p
        if x <= x1 and x <= x2:
            xc, mult = x, 1
        elif x1 <= x2:
            xc, mult = x1, lam
        else:
            xc, mult = x2, lam2
        if y > half_p:
            yc = p - y
            mult = r - mult
        else:
            yc = y
        moved = (mult != 1)
        if moved:
            a_sc = (a_sc * mult) % r
            b_sc = (b_sc * mult) % r
        key = (((xc * xc) % p) * xc) % p  # complete G_6 invariant x^3 mod p
        return key, xc, yc, a_sc, b_sc, moved


def step_class_walk(curve: dict, key: int, xc: int, yc: int, a_sc: int, b_sc: int,
                    tx, ty, ts, ntab: int, escape: bool):
    p, a_curve, r = curve["p"], curve["a"], curve["r"]
    mask = ntab - 1
    idx = ((key * HASH_C) >> 20) & mask
    while xc == tx[idx]:
        idx = (idx + 1) & mask
    pt = ec_add((xc, yc), (tx[idx], ty[idx]), a_curve, p)
    if pt is None:
        idx = (idx + 1) & mask
        pt = ec_add((xc, yc), (tx[idx], ty[idx]), a_curve, p)
    a_next = (a_sc + ts[idx]) % r
    k_next, xc_n, yc_n, a_n, b_n, moved = canon_point(curve, pt[0], pt[1], a_next, b_sc)
    if escape and moved and (((k_next * HASH_C) >> 20) & mask) == idx:
        idx2 = (idx + 1) & mask
        while xc == tx[idx2]:
            idx2 = (idx2 + 1) & mask
        pt2 = ec_add((xc, yc), (tx[idx2], ty[idx2]), a_curve, p)
        if pt2 is None:
            idx2 = (idx2 + 1) & mask
            pt2 = ec_add((xc, yc), (tx[idx2], ty[idx2]), a_curve, p)
        a_next2 = (a_sc + ts[idx2]) % r
        k_next, xc_n, yc_n, a_n, b_n, _ = canon_point(curve, pt2[0], pt2[1], a_next2, b_sc)
    return k_next, xc_n, yc_n, a_n, b_n


def fill_restarted_table(curve: dict, tx, ty, ts, D_sz: int, ntab: int, escape: bool, seed: int):
    """Fill a shared table of D_sz distinct classes using sequential restarted class walks."""
    rng = random.Random(seed)
    p, a_c, r, P = curve["p"], curve["a"], curve["r"], curve["P"]
    table = {}
    restarts = 0

    def fresh():
        while True:
            a0 = rng.randrange(1, r)
            pt = ec_mul(a0, P, a_c, p)
            key, xc, yc, ac, _, _ = canon_point(curve, pt[0], pt[1], a0, 0)
            if key not in table:
                return key, xc, yc, ac

    key, xc, yc, ac = fresh()
    table[key] = ac
    while len(table) < D_sz:
        key, xc, yc, ac, _ = step_class_walk(curve, key, xc, yc, ac, 0, tx, ty, ts, ntab, escape)
        if key in table:
            restarts += 1
            key, xc, yc, ac = fresh()
            table[key] = ac
        else:
            table[key] = ac
    return table, restarts


def fill_uniform_table(curve: dict, D_sz: int, seed: int):
    """Uncorrelated uniform-table control via fixed-stride arithmetic progression."""
    rng = random.Random(seed)
    p, a_c, r, P = curve["p"], curve["a"], curve["r"], curve["P"]
    delta = rng.randrange(2, r // 2)
    step_pt = ec_mul(delta, P, a_c, p)
    table = {}
    a_cur = rng.randrange(1, r)
    pt = ec_mul(a_cur, P, a_c, p)
    while len(table) < D_sz:
        if pt is None:
            a_cur = rng.randrange(1, r)
            pt = ec_mul(a_cur, P, a_c, p)
            continue
        key, _, _, ac, _, _ = canon_point(curve, pt[0], pt[1], a_cur, 0)
        if key not in table:
            table[key] = ac
        pt = ec_add(pt, step_pt, a_c, p)
        a_cur = (a_cur + delta) % r
    return table


def run_target_trials(curve: dict, tx, ty, ts, table: dict, ntab: int, escape: bool,
                      num_targets: int, seed: int):
    """Run `num_targets` fresh random target walks until table hit or first class repeat.
    Every hit recovers k = (a_tab - a_cur) * b_cur^{-1} mod r and verifies [k]P == Q."""
    rng = random.Random(seed)
    p, a_c, r, P = curve["p"], curve["a"], curve["r"], curve["P"]
    hits = 0
    verified = 0
    for _ in range(num_targets):
        secret = rng.randrange(2, r - 1)
        Q = ec_mul(secret, P, a_c, p)
        # Fresh random starting point a0*P + b0*Q
        while True:
            a0 = rng.randrange(1, r)
            b0 = rng.randrange(1, r)
            pt = ec_add(ec_mul(a0, P, a_c, p), ec_mul(b0, Q, a_c, p), a_c, p)
            if pt is not None:
                break
        key, xc, yc, ac, bc, _ = canon_point(curve, pt[0], pt[1], a0, b0)
        visited = set()
        while True:
            a_tab = table.get(key)
            if a_tab is not None:
                k_rec = ((a_tab - ac) * pow(bc, -1, r)) % r
                hits += 1
                if k_rec == secret and ec_mul(k_rec, P, a_c, p) == Q:
                    verified += 1
                break
            if key in visited:
                break
            visited.add(key)
            key, xc, yc, ac, bc = step_class_walk(curve, key, xc, yc, ac, bc, tx, ty, ts, ntab, escape)
    assert hits == verified
    return hits, verified


# ============================================================================
# 3. Exact Binomial Maximum-Likelihood Estimator for P_hit(alpha) = 1 - exp(-c*alpha)
# ============================================================================

def fit_hazard_mle(alphas: list, hits_list: list, trials_list: list):
    """
    Fit c in P_hit(alpha) = 1 - exp(-c * alpha) by exact binomial maximum likelihood.
    Returns c_hat, expected Fisher SE, observed Fisher SE, 95% Wald CI, and Pearson chi^2.
    """
    def score(c: float) -> float:
        s = 0.0
        for a, h, n in zip(alphas, hits_list, trials_list):
            e = math.exp(-c * a)
            if h > 0:
                s += h * a * e / (1.0 - e)
            s -= (n - h) * a
        return s

    # Handle boundary case (all hits) gracefully, though not expected at alpha=0.5
    lo, hi = 1e-6, 20.0
    while score(hi) > 0:
        hi *= 2.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if score(mid) > 0:
            lo = mid
        else:
            hi = mid
    c_hat = 0.5 * (lo + hi)

    info_exp = 0.0
    info_obs = 0.0
    chi2 = 0.0
    for a, h, n in zip(alphas, hits_list, trials_list):
        e = math.exp(-c_hat * a)
        p_hat = 1.0 - e
        info_exp += n * a * a * e / (1.0 - e)
        if h > 0:
            info_obs += h * a * a * e / ((1.0 - e) ** 2)
        se_p = math.sqrt(p_hat * (1.0 - p_hat) / n)
        chi2 += ((h / n - p_hat) / se_p) ** 2

    se_exp = 1.0 / math.sqrt(info_exp)
    se_obs = 1.0 / math.sqrt(info_obs) if info_obs > 0 else se_exp
    return {
        "c_hat": round(c_hat, 4),
        "se_exp": round(se_exp, 4),
        "se_obs": round(se_obs, 4),
        "ci95": [round(max(0.0, c_hat - 1.96 * se_exp), 4), round(c_hat + 1.96 * se_exp, 4)],
        "chi2_df3": round(chi2, 2),
    }


def ratio_delta_method(mle_num: dict, mle_den: dict):
    c1, s1 = mle_num["c_hat"], mle_num["se_exp"]
    c2, s2 = mle_den["c_hat"], mle_den["se_exp"]
    r = c1 / c2
    se_r = r * math.sqrt((s1 / c1) ** 2 + (s2 / c2) ** 2)
    return {
        "ratio_G6_over_neg": round(r, 4),
        "se": round(se_r, 4),
        "ci95": [round(max(0.0, r - 1.96 * se_r), 4), round(r + 1.96 * se_r, 4)],
    }


def p_hit_uniform_theory(alpha: float) -> float:
    return math.sqrt(math.pi / 2.0) * alpha * math.exp(0.5 * alpha * alpha) * math.erfc(alpha / math.sqrt(2.0))


def run_arm(curves: list, alphas: tuple, n_maps: int, targets_per_map: int,
            ntab: int, escape: bool, uniform_ctrl: bool, arm_seed: int):
    trials_per_cell = n_maps * targets_per_map
    arm_data = {}
    arm_hits = 0
    arm_ver = 0
    for c_idx, curve in enumerate(curves):
        N = curve["N"]
        sqrt_N = math.sqrt(N)
        cell_rows = []
        hits_vec = []
        trials_vec = []
        for a_idx, alpha in enumerate(alphas):
            D_sz = int(round(alpha * sqrt_N))
            cell_h = 0
            cell_v = 0
            per_map = []
            restarts_l = []
            for m in range(n_maps):
                s_base = arm_seed + c_idx * 10000 + a_idx * 1000 + m * 37
                tx, ty, ts = build_jump_table(curve, ntab, seed=s_base)
                if uniform_ctrl:
                    table = fill_uniform_table(curve, D_sz, seed=s_base + 11)
                    rst = 0
                else:
                    table, rst = fill_restarted_table(curve, tx, ty, ts, D_sz, ntab, escape, seed=s_base + 11)
                h, v = run_target_trials(curve, tx, ty, ts, table, ntab, escape, targets_per_map, seed=s_base + 23)
                cell_h += h
                cell_v += v
                per_map.append(h)
                restarts_l.append(rst)
            arm_hits += cell_h
            arm_ver += cell_v
            hits_vec.append(cell_h)
            trials_vec.append(trials_per_cell)
            cell_rows.append({
                "alpha": alpha, "D": D_sz, "trials": trials_per_cell,
                "hits": cell_h, "hit_rate": round(cell_h / trials_per_cell, 4),
                "per_map_hits": per_map,
                "mean_restarts": round(statistics.mean(restarts_l), 1),
            })
        mle = fit_hazard_mle(list(alphas), hits_vec, trials_vec)
        key = (curve["bits"], curve["family"])
        arm_data[key] = {
            "curve": {k: curve[k] for k in ("family", "bits", "p", "a", "b", "r", "N")},
            "cells": cell_rows,
            "mle": mle,
        }
    # Compute 20-bit, 22-bit, and pooled ratios
    ratios = {}
    for bits in (20, 22):
        ratios[str(bits)] = ratio_delta_method(arm_data[(bits, "G6")]["mle"], arm_data[(bits, "negation")]["mle"])
    # Pooled across 20 and 22 bits for each family
    pooled_mle = {}
    for fam in ("negation", "G6"):
        h_pool = [
            arm_data[(20, fam)]["cells"][i]["hits"] + arm_data[(22, fam)]["cells"][i]["hits"]
            for i in range(len(alphas))
        ]
        n_pool = [
            arm_data[(20, fam)]["cells"][i]["trials"] + arm_data[(22, fam)]["cells"][i]["trials"]
            for i in range(len(alphas))
        ]
        pooled_mle[fam] = fit_hazard_mle(list(alphas), h_pool, n_pool)
    ratios["pooled"] = ratio_delta_method(pooled_mle["G6"], pooled_mle["negation"])
    return arm_data, pooled_mle, ratios, arm_hits, arm_ver


def main():
    t0 = time.perf_counter()

    # 1. Construct 4 verified prime-order curves: negation & G_6 at 20 and 22 bits
    c20_neg = find_general_prime_order_curve(20, seed_offset=5)
    c22_neg = find_general_prime_order_curve(22, seed_offset=5)
    c20_g6 = find_g6_prime_order_curve(20, seed_offset=5)
    c22_g6 = find_g6_prime_order_curve(22, seed_offset=5)
    curves = [c20_neg, c22_neg, c20_g6, c22_g6]

    alphas = (0.5, 1.0, 2.0, 4.0)

    # Arm A: Primary clean cycle-escaped L=256 walks, restarted tables, 10 maps x 6 targets = 60 trials/cell
    armA_data, armA_pool, armA_ratios, hA, vA = run_arm(
        curves, alphas, n_maps=10, targets_per_map=6, ntab=256, escape=True, uniform_ctrl=False, arm_seed=100000
    )
    # Arm B: Diagnostic unescaped L=32 walks, restarted tables, 10 maps x 4 targets = 40 trials/cell
    armB_data, armB_pool, armB_ratios, hB, vB = run_arm(
        curves, alphas, n_maps=10, targets_per_map=4, ntab=32, escape=False, uniform_ctrl=False, arm_seed=400000
    )
    # Arm C: Control cycle-escaped L=256 walks, uncorrelated uniform tables, 10 maps x 4 targets = 40 trials/cell
    armC_data, armC_pool, armC_ratios, hC, vC = run_arm(
        curves, alphas, n_maps=10, targets_per_map=4, ntab=256, escape=True, uniform_ctrl=True, arm_seed=700000
    )

    total_hits = hA + hB + hC
    total_verified = vA + vB + vC
    elapsed = time.perf_counter() - t0
    ru_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_rss_mb = (ru_rss / (1024.0 * 1024.0)) if sys.platform == "darwin" else (ru_rss / 1024.0)

    # Exact theoretical uniform-table effective c_eff fitted to p_hit_uniform_theory(alpha)
    theo_p = [p_hit_uniform_theory(a) for a in alphas]
    theo_mle = fit_hazard_mle(list(alphas), [p * 1000.0 for p in theo_p], [1000.0] * len(alphas))

    ok = (
        total_hits == total_verified
        and total_hits > 0
        and peak_rss_mb < 500.0
        and c20_neg["r"].bit_length() == 20 and c22_neg["r"].bit_length() == 22
        and c20_g6["r"].bit_length() == 20 and c22_g6["r"].bit_length() == 22
    )

    summary = {
        "ok": ok,
        "r20_neg": c20_neg["r"],
        "r22_neg": c22_neg["r"],
        "r20_g6": c20_g6["r"],
        "r22_g6": c22_g6["r"],
        "total_hits": total_hits,
        "verified_hits": total_verified,
        "armA_c20_neg": armA_data[(20, "negation")]["mle"]["c_hat"],
        "armA_c20_g6": armA_data[(20, "G6")]["mle"]["c_hat"],
        "armA_ratio_20": armA_ratios["20"]["ratio_G6_over_neg"],
        "armA_c22_neg": armA_data[(22, "negation")]["mle"]["c_hat"],
        "armA_c22_g6": armA_data[(22, "G6")]["mle"]["c_hat"],
        "armA_ratio_22": armA_ratios["22"]["ratio_G6_over_neg"],
        "armA_ratio_pooled": armA_ratios["pooled"]["ratio_G6_over_neg"],
        "armB_L32_c20_neg": armB_data[(20, "negation")]["mle"]["c_hat"],
        "armB_L32_c20_g6": armB_data[(20, "G6")]["mle"]["c_hat"],
        "armB_L32_ratio_pooled": armB_ratios["pooled"]["ratio_G6_over_neg"],
        "armC_unif_ratio_pooled": armC_ratios["pooled"]["ratio_G6_over_neg"],
        "theory_uniform_c_eff": theo_mle["c_hat"],
    }

    for label, data, pool, rats in [
        ("Arm A (Primary: cycle-escaped L=256, restarted tables, 60 trials/cell)", armA_data, armA_pool, armA_ratios),
        ("Arm B (Diagnostic: unescaped L=32, restarted tables, 40 trials/cell)", armB_data, armB_pool, armB_ratios),
        ("Arm C (Control: cycle-escaped L=256, uniform tables, 40 trials/cell)", armC_data, armC_pool, armC_ratios),
    ]:
        sys.stderr.write(f"=== {label} ===\n")
        for key in ((20, "negation"), (20, "G6"), (22, "negation"), (22, "G6")):
            entry = data[key]
            sys.stderr.write(f"  {key}: curve={json.dumps(entry['curve'])}\n")
            sys.stderr.write(f"    MLE={json.dumps(entry['mle'])}\n")
            for cr in entry["cells"]:
                sys.stderr.write(f"    cell={json.dumps(cr)}\n")
        sys.stderr.write(f"  POOLED MLE: {json.dumps(pool)}\n")
        sys.stderr.write(f"  RATIOS (c_G6/c_neg): {json.dumps(rats)}\n")
    sys.stderr.write(f"Theoretical uniform-table effective c: {theo_mle['c_hat']} (p_hit={[round(x,4) for x in theo_p]})\n")
    sys.stderr.write(f"Verified hits: {total_verified}/{total_hits}, peak_rss_mb: {peak_rss_mb:.1f} MB, elapsed: {elapsed:.2f}s\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

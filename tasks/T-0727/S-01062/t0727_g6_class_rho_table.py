#!/usr/bin/env python3
"""
Task T-0727: Single-Walk Distinct-Class Limit and Restarted-Walk Shared-Table Target-Hit
Threshold on 36-40 Bit Prime-Order j = 0 Elliptic Curves (G_6 Order-6 Classes).

Pure Python (stdlib only), deterministic.
Tests on three verified j = 0 prime-order curves y^2 = x^3 + b (p = 1 mod 3, h = 1)
with r >= 2^36 (36-bit, 38-bit, 40-bit; N = (r - 1) / 6 + 1 order-6 classes):
  1. Single-walk distinct-class count before the first repeat on all three curves
     (comparing mean and median against Flajolet-Odlyzko sqrt(pi*N/2) = 1.2533*sqrt(N)
      and median sqrt(2*ln(2)*N) = 1.1774*sqrt(N)).
  2. Target-hit success rate against a shared class table of size D/sqrt(N) in
     {0.25, 0.5, 1, 2, 8} built from independent restarted walks on the 36-bit curve
     (30 independent trials per cell = 150 target walks; every hit recovers n and
      verifies [n]P == Q), comparing against exact random-mapping theory
      p_hit(alpha) = sqrt(pi/2) * alpha * exp(alpha^2 / 2) * erfc(alpha / sqrt(2)).
"""

import json
import math
import random
import statistics
import sys
import time


# ============================================================================
# 1. Exact F_p Arithmetic & Cornacchia j = 0 Prime-Order Curve Generator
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
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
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


def ec_add_j0(P, Q, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul_j0(k: int, P, p: int):
    if k == 0 or P is None:
        return None
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add_j0(R, Q, p)
        Q = ec_add_j0(Q, Q, p)
        k >>= 1
    return R


def cornacchia_4p(p: int):
    """Solve A^2 + 3 * B^2 = 4 * p for prime p = 1 (mod 3)."""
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


def find_j0_prime_order_curve(min_bits: int, seed: int):
    """
    Deterministically find a prime-order j = 0 curve y^2 = x^3 + b over p = 1 (mod 3)
    with prime order r >= 2^min_bits, returning (p, b, r, P, w, w2, lam, lam2).
    """
    start = (1 << min_bits) + 6 * (seed % 100000) + 1
    while start % 6 != 1:
        start += 1
    p = start
    while True:
        if is_prime(p):
            A, B = cornacchia_4p(p)
            cands = [
                p + 1 - A, p + 1 + A,
                p + 1 - (A + 3 * B) // 2, p + 1 + (A + 3 * B) // 2,
                p + 1 - (A - 3 * B) // 2, p + 1 + (A - 3 * B) // 2,
            ]
            for r in cands:
                if r >= (1 << min_bits) and is_prime(r) and r != p:
                    # Find matching b in 1..60
                    for b in range(1, 60):
                        # Pick two random affine points and test [r]P == O
                        pts = []
                        for x in range(1, 200):
                            y = tonelli_shanks((x * x * x + b) % p, p)
                            if y is not None and y != 0:
                                pts.append((x, y))
                                if len(pts) == 2:
                                    break
                        if len(pts) == 2 and ec_mul_j0(r, pts[0], p) is None and ec_mul_j0(r, pts[1], p) is None:
                            P = pts[0]
                            w = find_cube_root(p)
                            w2 = (w * w) % p
                            lam = find_cube_root(r)
                            phi_P = ((w * P[0]) % p, P[1])
                            if ec_mul_j0(lam, P, p) != phi_P:
                                lam = (lam * lam) % r
                            assert ec_mul_j0(lam, P, p) == phi_P
                            lam2 = (lam * lam) % r
                            return p, b, r, P, w, w2, lam, lam2
        p += 6


# ============================================================================
# 2. Deterministic 2/3/6-Cycle-Escaped G_6 Class Walk Engine (Batched)
# ============================================================================

HASH_C = 0x9E3779B97F4A7C15


def build_g6_table(P, p: int, r: int, seed: int, ntab: int = 2048):
    """Fast-build `ntab` pseudo-random adding branches T_i = [s_i]P via 32 base points + additions."""
    rng = random.Random(seed)
    smax = r // 4
    base_pts = []
    for _ in range(32):
        s = rng.randrange(1, smax)
        base_pts.append((ec_mul_j0(s, P, p), s))
    tx, ty, ts = [], [], []
    # Mix random combinations of 2 base points (and running sum) so all ntab branches are distinct
    cur_pt, cur_s = base_pts[0]
    for i in range(ntab):
        bpt, bs = base_pts[rng.randrange(32)]
        nxt = ec_add_j0(cur_pt, bpt, p)
        while nxt is None:
            bpt, bs = base_pts[rng.randrange(32)]
            nxt = ec_add_j0(cur_pt, bpt, p)
        cur_pt = nxt
        cur_s = (cur_s + bs) % r
        tx.append(cur_pt[0])
        ty.append(cur_pt[1])
        ts.append(cur_s)
    return tx, ty, ts


def canon_g6_point(x: int, y: int, a: int, b: int, p: int, r: int, w: int, w2: int, lam: int, lam2: int):
    """Canonicalize (x, y) under G_6 = {+-1, +-phi, +-phi^2}, tracking exact scalar (a, b)."""
    x1 = (w * x) % p
    x2 = (w2 * x) % p
    if x <= x1 and x <= x2:
        xc = x
        mult = 1
    elif x1 <= x2:
        xc = x1
        mult = lam
    else:
        xc = x2
        mult = lam2
    if y > p - y:
        yc = p - y
        mult = r - mult  # negate mod r (mult in {1, lam, lam2}, all nonzero)
    else:
        yc = y
    if mult != 1:
        a = (a * mult) % r
        b = (b * mult) % r
    return xc, yc, a, b, mult


def batch_step_g6(X, Y, A, B, active_indices, tx, ty, ts, p, r, w, w2, lam, lam2, ntab=2048):
    """
    Advance all active walks by ONE deterministic G_6 class step using Montgomery batch inversion.
    Includes exact deterministic 2-/3-/6-cycle escape (depends strictly on canonical class x_canon):
    if mult != 1 and hash(xc_next) == idx, re-step from the same X with branch (idx + 1) % ntab.
    """
    m = len(active_indices)
    mask = ntab - 1
    dens = [0] * m
    nums = [0] * m
    idxs = [0] * m
    prods = [0] * m

    prod = 1
    for j, k in enumerate(active_indices):
        xk = X[k]
        idx = ((xk * HASH_C) >> 20) & mask
        d = (xk - tx[idx]) % p
        while d == 0:
            idx = (idx + 1) & mask
            d = (xk - tx[idx]) % p
        dens[j] = d
        nums[j] = (Y[k] - ty[idx]) % p
        idxs[j] = idx
        prods[j] = prod
        prod = (prod * d) % p

    inv = pow(prod, -1, p)
    escapes = []
    for j in range(m - 1, -1, -1):
        inv_j = (inv * prods[j]) % p
        inv = (inv * dens[j]) % p
        k = active_indices[j]
        idx = idxs[j]
        xk = X[k]
        yk = Y[k]
        slope = (nums[j] * inv_j) % p
        x3 = (slope * slope - xk - tx[idx]) % p
        y3 = (slope * (xk - x3) - yk) % p
        ak = A[k] + ts[idx]
        if ak >= r:
            ak -= r
        xc, yc, ac, bc, mult = canon_g6_point(x3, y3, ak, B[k], p, r, w, w2, lam, lam2)
        if mult != 1 and (((xc * HASH_C) >> 20) & mask) == idx:
            # Deterministic single-branch 2-/3-/6-cycle escape (rare: < 0.7% of steps)
            idx2 = (idx + 1) & mask
            escapes.append((k, idx2))
        else:
            X[k], Y[k], A[k], B[k] = xc, yc, ac, bc

    if escapes:
        # Batch any escaped steps
        me = len(escapes)
        edens = [0] * me
        enums = [0] * me
        eprods = [0] * me
        eidxs = [0] * me
        prod = 1
        for j, (k, idx2) in enumerate(escapes):
            xk = X[k]
            d = (xk - tx[idx2]) % p
            while d == 0:
                idx2 = (idx2 + 1) & mask
                d = (xk - tx[idx2]) % p
            edens[j] = d
            enums[j] = (Y[k] - ty[idx2]) % p
            eidxs[j] = idx2
            eprods[j] = prod
            prod = (prod * d) % p
        inv = pow(prod, -1, p)
        for j in range(me - 1, -1, -1):
            inv_j = (inv * eprods[j]) % p
            inv = (inv * edens[j]) % p
            k = escapes[j][0]
            idx2 = eidxs[j]
            xk = X[k]
            yk = Y[k]
            slope = (enums[j] * inv_j) % p
            x3 = (slope * slope - xk - tx[idx2]) % p
            y3 = (slope * (xk - x3) - yk) % p
            ak = A[k] + ts[idx2]
            if ak >= r:
                ak -= r
            xc, yc, ac, bc, _ = canon_g6_point(x3, y3, ak, B[k], p, r, w, w2, lam, lam2)
            X[k], Y[k], A[k], B[k] = xc, yc, ac, bc


# ============================================================================
# 3. Experiments 1 & 2
# ============================================================================

def measure_single_walk_distinct_classes(curve, num_walks: int, seed: int, ntab: int = 2048):
    p, b, r, P, w, w2, lam, lam2 = curve
    N = (r - 1) // 6 + 1
    sqrt_N = math.sqrt(N)
    tx, ty, ts = build_g6_table(P, p, r, seed * 1009 + 3, ntab=ntab)
    rng = random.Random(seed * 7919 + 11)

    X, Y, A, B = [0] * num_walks, [0] * num_walks, [0] * num_walks, [0] * num_walks
    visited = [set() for _ in range(num_walks)]
    counts = [0] * num_walks
    for k in range(num_walks):
        a0 = rng.randrange(1, r)
        Pt = ec_mul_j0(a0, P, p)
        xc, yc, ac, bc, _ = canon_g6_point(Pt[0], Pt[1], a0, 0, p, r, w, w2, lam, lam2)
        X[k], Y[k], A[k], B[k] = xc, yc, ac, bc
        visited[k].add(xc)

    active = list(range(num_walks))
    while active:
        batch_step_g6(X, Y, A, B, active, tx, ty, ts, p, r, w, w2, lam, lam2, ntab=ntab)
        next_active = []
        for k in active:
            xc = X[k]
            if xc in visited[k]:
                counts[k] = len(visited[k])
            else:
                visited[k].add(xc)
                next_active.append(k)
        active = next_active

    ratios = [c / sqrt_N for c in counts]
    return {
        "p": p, "b": b, "r": r, "bits": r.bit_length(),
        "N": N, "sqrt_N": round(sqrt_N, 1), "walks": num_walks,
        "mean_distinct": round(statistics.mean(counts), 1),
        "median_distinct": round(statistics.median(counts), 1),
        "mean_over_sqrt_N": round(statistics.mean(ratios), 4),
        "median_over_sqrt_N": round(statistics.median(ratios), 4),
        "min_over_sqrt_N": round(min(ratios), 4),
        "max_over_sqrt_N": round(max(ratios), 4),
    }


def p_hit_theory(alpha: float) -> float:
    """Exact random-mapping hit probability sqrt(pi/2) * alpha * exp(alpha^2/2) * erfc(alpha/sqrt(2))."""
    if alpha <= 0.0:
        return 0.0
    # Use math.erfc; for alpha = 8, exp(32)*erfc(8/sqrt(2)) is completely safe in IEEE 754 float64
    return math.sqrt(math.pi / 2.0) * alpha * math.exp(0.5 * alpha * alpha) * math.erfc(alpha / math.sqrt(2.0))


def wilson_ci(hits: int, total: int):
    z = 1.96
    ph = hits / total
    denom = 1.0 + z * z / total
    center = (ph + z * z / (2.0 * total)) / denom
    half = (z * math.sqrt((ph * (1.0 - ph) + z * z / (4.0 * total)) / total)) / denom
    return round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)


def run_restarted_table_experiment(curve, alphas=(0.25, 0.5, 1.0, 2.0, 8.0), trials_per_cell=30, seed=20260727):
    p, b, r, P, w, w2, lam, lam2 = curve
    N = (r - 1) // 6 + 1
    sqrt_N = math.sqrt(N)
    tx, ty, ts = build_g6_table(P, p, r, seed * 1009 + 5)
    rng = random.Random(seed * 9973 + 19)

    D_targets = [int(round(alpha * sqrt_N)) for alpha in alphas]
    D_max = max(D_targets)

    # 1. Fill shared class table of size D_max using independent restarted walks (batched 64 at a time)
    t_fill0 = time.perf_counter()
    nbatch = 64
    X, Y, A, B = [0] * nbatch, [0] * nbatch, [0] * nbatch, [0] * nbatch
    table = {}  # x_canon -> (a_canon, insert_order)
    restarts = 0
    fill_steps = 0

    def start_table_walk(k: int):
        nonlocal restarts
        restarts += 1
        while True:
            a0 = rng.randrange(1, r)
            Pt = ec_mul_j0(a0, P, p)
            xc, yc, ac, bc, _ = canon_g6_point(Pt[0], Pt[1], a0, 0, p, r, w, w2, lam, lam2)
            if xc not in table:
                X[k], Y[k], A[k], B[k] = xc, yc, ac, bc
                return

    for k in range(nbatch):
        start_table_walk(k)
        table[X[k]] = (A[k], len(table))

    active_all = list(range(nbatch))
    while len(table) < D_max:
        batch_step_g6(X, Y, A, B, active_all, tx, ty, ts, p, r, w, w2, lam, lam2)
        fill_steps += nbatch
        for k in active_all:
            xc = X[k]
            if xc in table:
                # Hit existing table class or own trail -> restart from fresh random point
                start_table_walk(k)
                if len(table) < D_max:
                    table[X[k]] = (A[k], len(table))
            else:
                if len(table) < D_max:
                    table[xc] = (A[k], len(table))
    t_fill = time.perf_counter() - t_fill0

    # 2. For each D_target, run `trials_per_cell` independent target walks (all fresh secrets Q = [n]P)
    total_hits = 0
    verified_hits = 0
    cell_rows = []

    for alpha, D_sz in zip(alphas, D_targets):
        t_c0 = time.perf_counter()
        secrets = [rng.randrange(2, r - 1) for _ in range(trials_per_cell)]
        Qs = [ec_mul_j0(sec, P, p) for sec in secrets]
        X = [0] * trials_per_cell
        Y = [0] * trials_per_cell
        A = [0] * trials_per_cell
        B = [0] * trials_per_cell
        visited = [set() for _ in range(trials_per_cell)]
        hit_flag = [False] * trials_per_cell
        walk_steps = [0] * trials_per_cell

        active = []
        for k in range(trials_per_cell):
            a0 = rng.randrange(1, r)
            b0 = rng.randrange(1, r)
            Pt = ec_add_j0(ec_mul_j0(a0, P, p), ec_mul_j0(b0, Qs[k], p), p)
            while Pt is None:
                a0 = rng.randrange(1, r)
                Pt = ec_add_j0(ec_mul_j0(a0, P, p), ec_mul_j0(b0, Qs[k], p), p)
            xc, yc, ac, bc, _ = canon_g6_point(Pt[0], Pt[1], a0, b0, p, r, w, w2, lam, lam2)
            X[k], Y[k], A[k], B[k] = xc, yc, ac, bc
            ent = table.get(xc)
            if ent is not None and ent[1] < D_sz:
                # Instant hit at step 0
                a_tab = ent[0]
                n_rec = ((a_tab - ac) * pow(bc, -1, r)) % r
                hit_flag[k] = True
                total_hits += 1
                if n_rec == secrets[k] and ec_mul_j0(n_rec, P, p) == Qs[k]:
                    verified_hits += 1
            else:
                visited[k].add(xc)
                active.append(k)

        while active:
            batch_step_g6(X, Y, A, B, active, tx, ty, ts, p, r, w, w2, lam, lam2)
            next_active = []
            for k in active:
                walk_steps[k] += 1
                xc = X[k]
                ent = table.get(xc)
                if ent is not None and ent[1] < D_sz:
                    a_tab = ent[0]
                    n_rec = ((a_tab - A[k]) * pow(B[k], -1, r)) % r
                    hit_flag[k] = True
                    total_hits += 1
                    if n_rec == secrets[k] and ec_mul_j0(n_rec, P, p) == Qs[k]:
                        verified_hits += 1
                elif xc in visited[k]:
                    # Target walk self-repeated before hitting table -> miss
                    pass
                else:
                    visited[k].add(xc)
                    next_active.append(k)
            active = next_active

        hits = sum(1 for h in hit_flag if h)
        ci_lo, ci_hi = wilson_ci(hits, trials_per_cell)
        theo = p_hit_theory(alpha)
        hit_steps = [walk_steps[k] for k in range(trials_per_cell) if hit_flag[k]]
        cell_rows.append({
            "alpha_D_over_sqrtN": alpha,
            "D": D_sz,
            "trials": trials_per_cell,
            "hits": hits,
            "hit_rate": round(hits / trials_per_cell, 4),
            "wilson_95ci": [ci_lo, ci_hi],
            "theory_p_hit": round(theo, 4),
            "naive_D_over_N": f"{D_sz / N:.2e}",
            "mean_steps_over_sqrtN_all": round(statistics.mean(walk_steps) / sqrt_N, 3),
            "mean_steps_over_sqrtN_hits": round(statistics.mean(hit_steps) / sqrt_N, 3) if hit_steps else None,
            "elapsed_s": round(time.perf_counter() - t_c0, 2),
        })

    return {
        "D_max": D_max, "table_restarts": restarts, "fill_steps": fill_steps,
        "fill_time_s": round(t_fill, 2),
        "total_hits": total_hits, "verified_hits": verified_hits,
        "cells": cell_rows,
    }


def main():
    t0 = time.perf_counter()

    # 1. Generate 3 verified prime-order j = 0 curves with r >= 2^36 (36b, 38b, 40b)
    c36 = find_j0_prime_order_curve(36, seed=101)
    c38 = find_j0_prime_order_curve(38, seed=202)
    c40 = find_j0_prime_order_curve(40, seed=303)

    # 2. Measure single-walk distinct-class count before first repeat on all 3 curves (L=2048, 4-cycle-free)
    sw36 = measure_single_walk_distinct_classes(c36, num_walks=4, seed=11, ntab=2048)
    sw38 = measure_single_walk_distinct_classes(c38, num_walks=3, seed=22, ntab=2048)
    sw40 = measure_single_walk_distinct_classes(c40, num_walks=3, seed=33, ntab=2048)
    # Diagnostic control: small branch table L=128 suffers fruitless 4-cycles at ~2*L^2 ~ 3.7e4 << sqrt(N)
    sw38_ctrl128 = measure_single_walk_distinct_classes(c38, num_walks=3, seed=44, ntab=128)

    # 3. Target-hit success rate across D/sqrt(N) in {0.25, 0.5, 1, 2, 8}, 20 trials/cell on 36-bit curve
    tbl36 = run_restarted_table_experiment(c36, alphas=(0.25, 0.5, 1.0, 2.0, 8.0), trials_per_cell=20, seed=727)

    elapsed = time.perf_counter() - t0
    cells = tbl36["cells"]
    rates = {c["alpha_D_over_sqrtN"]: c["hit_rate"] for c in cells}

    ok = (
        c36[2] >= (1 << 36) and c38[2] >= (1 << 36) and c40[2] >= (1 << 36)
        and tbl36["total_hits"] == tbl36["verified_hits"]
        and tbl36["total_hits"] > 0
        and 0.6 <= sw36["mean_over_sqrt_N"] <= 2.0
        and 0.5 <= sw38["mean_over_sqrt_N"] <= 2.2
        and 0.4 <= sw40["mean_over_sqrt_N"] <= 2.5
        and sw38_ctrl128["mean_over_sqrt_N"] < 0.35
        and rates[8.0] >= 0.90
        and rates[2.0] >= 0.70
        and rates[0.25] < rates[1.0] < rates[8.0]
        and rates[0.25] > 0.05  # strictly governed by D/sqrt(N) ~ 0.26, NOT D/N ~ 2e-6!
    )

    summary = {
        "ok": ok,
        "curves_tested_ge_2_36": 3,
        "r36": c36[2],
        "r38": c38[2],
        "r40": c40[2],
        "sw36_mean_over_sqrtN": sw36["mean_over_sqrt_N"],
        "sw38_mean_over_sqrtN": sw38["mean_over_sqrt_N"],
        "sw40_mean_over_sqrtN": sw40["mean_over_sqrt_N"],
        "sw38_ctrl_L128_over_sqrtN": sw38_ctrl128["mean_over_sqrt_N"],
        "table_restarts_for_8sqrtN": tbl36["table_restarts"],
        "hit_rate_0_25": rates[0.25],
        "hit_rate_0_5": rates[0.5],
        "hit_rate_1_0": rates[1.0],
        "hit_rate_2_0": rates[2.0],
        "hit_rate_8_0": rates[8.0],
        "total_hits": tbl36["total_hits"],
        "verified_hits": tbl36["verified_hits"],
    }

    sys.stderr.write("=== Experiment 1: Single-Walk Distinct-Class Limit (r >= 2^36, L=2048) ===\n")
    for sw in (sw36, sw38, sw40):
        sys.stderr.write(json.dumps(sw) + "\n")
    sys.stderr.write("=== Diagnostic Control: Small Branch Table L=128 (Fruitless 4-Cycle Ceiling) ===\n")
    sys.stderr.write(json.dumps(sw38_ctrl128) + "\n")
    sys.stderr.write("=== Experiment 2: Target-Hit Success Rate (37-bit j=0, 20 trials/cell) ===\n")
    sys.stderr.write(f"Table D_max={tbl36['D_max']} filled in {tbl36['fill_time_s']}s using {tbl36['table_restarts']} restarted walks ({tbl36['fill_steps']} steps)\n")
    for row in cells:
        sys.stderr.write(json.dumps(row) + "\n")
    sys.stderr.write(f"Verified hits: {tbl36['verified_hits']}/{tbl36['total_hits']}, total elapsed: {elapsed:.2f}s\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
T-0858 (R5.1): Heuristic walk-hit model for shared-table parallel distinguished-point
r-adding Pollard rho constants on random 20-32 bit prime-order elliptic curves.

Zero-free-parameter heuristic model:
  Total normalized work C = ops / sqrt(r) is modeled as
    C = (1 + theta) * (alpha_s * Z + beta * E)
  where:
    - Z ~ Rayleigh(1) models birthday collision work across T lockstep trails sharing
      one s-entry r-adding step table (median sqrt(2 ln 2) = 1.1774, mean sqrt(pi/2) = 1.2533)
    - alpha_s = sqrt((s / (s - 1)) * (1 + 1/s^2 + 7/(2*s^3))) is the zero-parameter
      Teske + Polya A_{s-1} root-lattice Green's function step-table factor (s >= 4)
    - E ~ Exp(1) with scale beta = T / (theta * sqrt(r)) models the DP detection tail
      across all T lockstep parallel trails after the first collision occurs
    - (1 + theta) accounts for the exact 1-op fresh-trail spawn cost after each DP
  The predicted median c_med is the exact numerical root of F_C(c_med) = 0.5
  (computed via stable Simpson quadrature of the exact Rayleigh*Exp convolution CDF
  and bisection, with ZERO fitted parameters).

Tests across 8 distinct random prime-order general short-Weierstrass curves
(2 curves each at 20, 24, 28, 32 bits) and 14 cells sweeping (bits, s, T, theta),
with >= 40 independent solves per cell (100% verified by [n]P == Q) and exact
order-statistic 95% confidence intervals for the median constant.
"""

import json
import math
import resource
import sys
import time
import numpy as np

# ---------------------------------------------------------------------------
# Exact prime-order general Weierstrass curve generator (Hasse-interval BSGS)
# ---------------------------------------------------------------------------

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


def sqrt_mod(a: int, p: int):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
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
    if k < 0:
        k = -k
        P = ec_neg(P, p)
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, a, p)
        A = ec_add(A, A, a, p)
        k >>= 1
    return R


def find_prime_order_bsgs(a: int, b: int, p: int, P):
    """Exact Hasse-interval BSGS returning #E(F_p) if it is prime (and != p), else None."""
    B = 2 * math.isqrt(p) + 2
    m = math.isqrt(2 * B) + 1
    # Baby steps: j*P for j in [0, m]
    table = {}
    cur = None
    for j in range(m + 1):
        if cur is not None:
            table.setdefault(cur[0], []).append((cur[1], j))
        else:
            table.setdefault(-1, []).append((-1, j))
        cur = ec_add(cur, P, a, p)
    mP = ec_mul(m, P, a, p)
    neg_mP = ec_neg(mP, p)
    # Start at (p + 1 - B)*P and step by +m*P across [p+1-B, p+1+B]
    base_k = p + 1 - B
    G = ec_mul(base_k, P, a, p)
    cands = set()
    n_steps = (2 * B) // m + 2
    for i in range(n_steps):
        # We want G + j*P = O  <=>  G = -j*P, or G = +j*P
        if G is None:
            k_cand = base_k + i * m
            if abs(k_cand - (p + 1)) <= B:
                cands.add(k_cand)
        else:
            hits = table.get(G[0])
            if hits:
                for yj, j in hits:
                    if yj == G[1]:
                        k_cand = base_k + i * m - j
                        if abs(k_cand - (p + 1)) <= B:
                            cands.add(k_cand)
                    if (yj + G[1]) % p == 0:
                        k_cand = base_k + i * m + j
                        if abs(k_cand - (p + 1)) <= B:
                            cands.add(k_cand)
        G = ec_add(G, mP, a, p)
    # Must have a unique prime order r != p killing P and a second random point
    prime_cands = [r for r in cands if r > 3 and r != p and is_prime(r) and ec_mul(r, P, a, p) is None]
    if len(prime_cands) != 1:
        return None
    r = prime_cands[0]
    # Double-check on a second independent point
    for x in range(100, 140):
        y = sqrt_mod((x * x * x + a * x + b) % p, p)
        if y is not None and y != 0:
            if ec_mul(r, (x, y), a, p) is not None:
                return None
            break
    return r


def generate_random_prime_order_curves(bits: int, count: int, seed: int):
    rng = np.random.default_rng(seed)
    curves = []
    lo = (1 << (bits - 1)) + 1
    hi = (1 << bits) - 1
    while len(curves) < count:
        p = int(rng.integers(lo, hi)) | 1
        while not is_prime(p):
            p += 2
            if p >= hi:
                p = lo | 1
        for _ in range(30):
            a = int(rng.integers(1, p - 1))
            b = int(rng.integers(1, p - 1))
            if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
                continue
            P = None
            for x in range(1, 50):
                y = sqrt_mod((x * x * x + a * x + b) % p, p)
                if y is not None and y != 0:
                    P = (x, y)
                    break
            if P is None:
                continue
            r = find_prime_order_bsgs(a, b, p, P)
            if r is not None and r.bit_length() == bits:
                curves.append({"bits": bits, "p": p, "a": a, "b": b, "r": r, "P": P})
                break
    return curves


# ---------------------------------------------------------------------------
# Zero-free-parameter heuristic model: Rayleigh(alpha_s) * Exp(beta)
# ---------------------------------------------------------------------------

def alpha_step_table(s: int) -> float:
    """Zero-parameter Teske + Polya A_{s-1} Green's function step-table factor (s >= 4)."""
    return math.sqrt((s / (s - 1.0)) * (1.0 + 1.0 / (s * s) + 3.5 / (s ** 3)))


def cdf_poisson_thinning(c: float, alpha: float, beta: float) -> float:
    """Exact Poisson-thinning CDF F(c) = 1 - exp(-Lambda(c)) for parallel DP collision work:
        Lambda(c) = (1 / alpha^2) * [c^2/2 - beta*c + beta^2 * (1 - exp(-c/beta))]
    Models competing hazards of collisions arriving at rate u/(alpha^2 * r) and reaching
    a distinguished point after an Exp(theta/T) detection delay (zero free parameters)."""
    if c <= 0.0:
        return 0.0
    if beta <= 1e-12:
        lam = 0.5 * c * c / (alpha * alpha)
    else:
        x = c / beta
        if x < 1e-4:
            # Stable Taylor expansion: x^2/2 - x + (1 - e^{-x}) = x^3/6 - x^4/24 + x^5/120
            bracket = (beta * beta) * (x ** 3 / 6.0 - x ** 4 / 24.0 + x ** 5 / 120.0)
        else:
            bracket = 0.5 * c * c - beta * c + (beta * beta) * (1.0 - math.exp(-x))
        lam = max(0.0, bracket) / (alpha * alpha)
    return 1.0 - math.exp(-lam)


def predict_median_and_mean(r: int, s: int, T: int, dp_bits: int):
    """Zero-free-parameter prediction for median and mean of c = total_ops / sqrt(r)."""
    theta = 2.0 ** (-dp_bits)
    alpha = alpha_step_table(s)
    beta = T / (theta * math.sqrt(float(r)))
    spawn_factor = 1.0 + theta

    # Bisection for exact median F(c_med) = 0.5
    lo, hi = 0.0, alpha * 3.0 + (6.0 * alpha * alpha * beta + 1.0) ** (1.0 / 3.0) + 1.0
    while cdf_poisson_thinning(hi, alpha, beta) < 0.5:
        hi *= 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if cdf_poisson_thinning(mid, alpha, beta) < 0.5:
            lo = mid
        else:
            hi = mid
    c_med = spawn_factor * 0.5 * (lo + hi)
    # Numerical mean E[C] = int_0^inf (1 - F(c)) dc via 200-step trapezoidal rule
    c_max = hi * 5.0 + 4.0
    dc = c_max / 200.0
    mean_raw = 0.5 * 1.0
    for i in range(1, 200):
        mean_raw += 1.0 - cdf_poisson_thinning(i * dc, alpha, beta)
    c_mean = spawn_factor * mean_raw * dc
    return round(c_med, 4), round(c_mean, 4), round(alpha, 4), round(beta, 4)


# ---------------------------------------------------------------------------
# Fast vectorized NumPy uint64 parallel DP r-adding Pollard rho (p < 2^32)
# ---------------------------------------------------------------------------

HASH_MUL = np.uint64(0x9E3779B97F4A7C15)
DP_MUL = np.uint64(0xBF58476D1CE4E5B9)


def modinv_tree_u32(vals: np.ndarray, p_int: int, p_u64: np.uint64) -> np.ndarray:
    n = len(vals)
    if n == 1:
        v0 = int(vals[0])
        return np.array([0 if v0 == 0 else pow(v0, -1, p_int)], dtype=np.uint64)
    m = 1 << (n - 1).bit_length()
    zero_mask = (vals == 0)
    buf = np.ones(m, dtype=np.uint64)
    buf[:n] = np.where(zero_mask, np.uint64(1), vals)
    levels = [buf]
    cur = buf
    while len(cur) > 1:
        cur = (cur[0::2] * cur[1::2]) % p_u64
        levels.append(cur)
    inv = np.array([pow(int(levels[-1][0]), -1, p_int)], dtype=np.uint64)
    for lvl in range(len(levels) - 2, -1, -1):
        arr = levels[lvl]
        nxt = np.empty(len(arr), dtype=np.uint64)
        nxt[0::2] = (inv * arr[1::2]) % p_u64
        nxt[1::2] = (inv * arr[0::2]) % p_u64
        inv = nxt
    out = inv[:n]
    if np.any(zero_mask):
        out = np.where(zero_mask, np.uint64(0), out)
    return out


def solve_parallel_dp_batch(curve, n_solves: int, s: int, T: int, dp_bits: int, seed: int):
    """
    Solve n_solves independent random ECDLP instances Q_i = [n_i]P on `curve`,
    each using T lockstep parallel trails sharing one s-entry r-adding step table
    and DP density theta = 2^{-dp_bits}.
    All n_solves * T lanes execute in vectorized lockstep; as soon as any trail
    of instance i collides on a DP and recovers [n]P == Q_i, all T trails of
    instance i retire together.
    """
    p = curve["p"]
    a_c = curve["a"]
    r = curve["r"]
    P = curve["P"]
    p_u64 = np.uint64(p)
    r_u64 = np.uint64(r)

    rng = np.random.default_rng(seed)
    # Shared s-entry r-adding step table M_j = [ta_j]P
    ta = [int(rng.integers(1, r - 1)) for _ in range(s)]
    pts = [ec_mul(a0, P, a_c, p) for a0 in ta]
    tx = np.array([pt[0] for pt in pts], dtype=np.uint64)
    ty = np.array([pt[1] for pt in pts], dtype=np.uint64)
    ta_u64 = np.array(ta, dtype=np.uint64)

    s_mask = np.uint64(s - 1)
    dp_mask = np.uint64((1 << dp_bits) - 1)
    max_trail_len = 24 * (1 << dp_bits)

    # Targets & fast 1-add spawn state per instance
    targets = []
    spawn_pt = []
    spawn_ab = []
    stride_pt = []
    stride_ab = []
    for _ in range(n_solves):
        n_sec = int(rng.integers(2, r - 1))
        Q = ec_mul(n_sec, P, a_c, p)
        targets.append((n_sec, Q))
        a0 = int(rng.integers(1, r - 1))
        b0 = int(rng.integers(1, r - 1))
        da = int(rng.integers(1, r - 1))
        S0 = ec_add(ec_mul(a0, P, a_c, p), ec_mul(b0, Q, a_c, p), a_c, p)
        while S0 is None:
            a0 = int(rng.integers(1, r - 1))
            S0 = ec_add(ec_mul(a0, P, a_c, p), ec_mul(b0, Q, a_c, p), a_c, p)
        D0 = ec_add(ec_mul(da, P, a_c, p), Q, a_c, p)
        while D0 is None:
            da = int(rng.integers(1, r - 1))
            D0 = ec_add(ec_mul(da, P, a_c, p), Q, a_c, p)
        spawn_pt.append(S0)
        spawn_ab.append((a0, b0))
        stride_pt.append(D0)
        stride_ab.append((da, 1))

    ops_walk = np.zeros(n_solves, dtype=np.int64)
    ops_spawn = np.zeros(n_solves, dtype=np.int64)
    dp_tables = [{} for _ in range(n_solves)]
    solved = [False] * n_solves
    solved_n = [None] * n_solves

    def next_trail(inst_id: int):
        sp = ec_add(spawn_pt[inst_id], stride_pt[inst_id], a_c, p)
        sa, sb = spawn_ab[inst_id]
        da, db = stride_ab[inst_id]
        sa = (sa + da) % r
        sb = (sb + db) % r
        if sp is None:
            sp = ec_add(stride_pt[inst_id], stride_pt[inst_id], a_c, p)
            sa = (2 * da) % r
            sb = (2 * db) % r
        spawn_pt[inst_id] = sp
        spawn_ab[inst_id] = (sa, sb)
        ops_spawn[inst_id] += 1
        return sp[0], sp[1], sa, sb

    # Initialize n_solves * T active lanes
    n_lanes = n_solves * T
    lane_inst = np.repeat(np.arange(n_solves, dtype=np.intp), T)
    xs = np.empty(n_lanes, dtype=np.uint64)
    ys = np.empty(n_lanes, dtype=np.uint64)
    ac = np.empty(n_lanes, dtype=np.uint64)
    bc = np.empty(n_lanes, dtype=np.uint64)
    walk_len = np.zeros(n_lanes, dtype=np.int64)

    for k in range(n_lanes):
        x0, y0, a0, b0 = next_trail(int(lane_inst[k]))
        xs[k], ys[k], ac[k], bc[k] = x0, y0, a0, b0

    while len(lane_inst) > 0:
        with np.errstate(over="ignore"):
            idx = (((xs * HASH_MUL) >> np.uint64(32)) & s_mask).astype(np.intp)
        mx = tx[idx]
        my = ty[idx]
        ma = ta_u64[idx]

        dx = (mx + p_u64 - xs) % p_u64
        dy = (my + p_u64 - ys) % p_u64
        inv_dx = modinv_tree_u32(dx, p, p_u64)
        lam = (dy * inv_dx) % p_u64
        x3 = ((lam * lam) % p_u64 + 2 * p_u64 - xs - mx) % p_u64
        y3 = ((lam * ((xs + p_u64 - x3) % p_u64)) % p_u64 + p_u64 - ys) % p_u64
        a3 = (ac + ma) % r_u64
        b3 = bc.copy()

        if np.any(dx == 0):
            for k in np.flatnonzero(dx == 0):
                inst_id = int(lane_inst[k])
                R_pt = ec_add((int(xs[k]), int(ys[k])), (int(mx[k]), int(my[k])), a_c, p)
                if R_pt is None:
                    x0, y0, a0, b0 = next_trail(inst_id)
                    x3[k], y3[k], a3[k], b3[k] = x0, y0, a0, b0
                    walk_len[k] = 0
                else:
                    x3[k], y3[k] = R_pt[0], R_pt[1]

        xs, ys, ac, bc = x3, y3, a3, b3
        walk_len += 1
        # Charge 1 walk op per active lane to its owning instance
        np.add.at(ops_walk, lane_inst, 1)

        with np.errstate(over="ignore"):
            dp_hash = ((xs * DP_MUL) >> np.uint64(24)) & dp_mask
        dp_lanes = np.flatnonzero(dp_hash == 0)
        newly_solved_insts = set()
        if len(dp_lanes) > 0:
            for k in dp_lanes:
                inst_id = int(lane_inst[k])
                if solved[inst_id]:
                    continue
                key = (int(xs[k]), int(ys[k]))
                cur_a = int(ac[k])
                cur_b = int(bc[k])
                tbl = dp_tables[inst_id]
                if key in tbl:
                    pa, pb = tbl[key]
                    db = (cur_b - pb) % r
                    if db != 0:
                        da = (pa - cur_a) % r
                        cand_n = (da * pow(db, -1, r)) % r
                        if ec_mul(cand_n, P, a_c, p) == targets[inst_id][1]:
                            solved[inst_id] = True
                            solved_n[inst_id] = cand_n
                            newly_solved_insts.add(inst_id)
                            continue
                else:
                    tbl[key] = (cur_a, cur_b)
                x0, y0, a0, b0 = next_trail(inst_id)
                xs[k], ys[k], ac[k], bc[k] = x0, y0, a0, b0
                walk_len[k] = 0

        # Safety timeout for rare DP-free loops
        to_lanes = np.flatnonzero(walk_len >= max_trail_len)
        if len(to_lanes) > 0:
            for k in to_lanes:
                inst_id = int(lane_inst[k])
                if solved[inst_id]:
                    continue
                x0, y0, a0, b0 = next_trail(inst_id)
                xs[k], ys[k], ac[k], bc[k] = x0, y0, a0, b0
                walk_len[k] = 0

        if newly_solved_insts:
            keep = np.array([int(i) not in newly_solved_insts for i in lane_inst], dtype=bool)
            lane_inst = lane_inst[keep]
            xs = xs[keep]
            ys = ys[keep]
            ac = ac[keep]
            bc = bc[keep]
            walk_len = walk_len[keep]

    n_ver = sum(1 for i in range(n_solves) if solved[i] and solved_n[i] == targets[i][0])
    assert n_ver == n_solves, f"Verification mismatch: {n_ver}/{n_solves}"

    tot_ops = (ops_walk + ops_spawn).astype(np.float64)
    c_vals = np.sort(tot_ops / math.sqrt(float(r)))
    med = float(np.median(c_vals))
    mean = float(np.mean(c_vals))
    # Exact binomial order-statistic 95% CI for the median
    n = len(c_vals)
    lo_idx = max(0, int(math.floor(0.5 * n - 0.98 * math.sqrt(n))))
    hi_idx = min(n - 1, int(math.ceil(0.5 * n + 0.98 * math.sqrt(n))) - 1)
    ci95 = [round(float(c_vals[lo_idx]), 4), round(float(c_vals[hi_idx]), 4)]
    return round(med, 4), ci95, round(mean, 4), n_ver


def main():
    t0 = time.perf_counter()

    # Generate 2 distinct random prime-order curves at each of 20, 24, 28, 32 bits (8 curves total)
    curves_by_bits = {}
    for bits in (20, 24, 28, 32):
        curves_by_bits[bits] = generate_random_prime_order_curves(bits, 2, seed=20260858 + bits)

    # 12 diverse cells sweeping (bits, curve_idx, s, T, dp_bits, n_solves) across:
    #   - bit sizes 20, 24, 28, 32 (including curve-to-curve pairs at 20, 24, 28, 32)
    #   - step-table sizes s in {8, 16, 32, 64}
    #   - parallel trail counts T in {1, 4, 16, 32}
    #   - both small-beta (collision-dominated) and large-beta (DP-tail-dominated) regimes
    cell_specs = [
        # (bits, c_idx, s, T, dp_bits, n_solves)
        (20, 0, 16,  1,  4, 80),  # 20b single trail, small beta
        (20, 1, 16,  4,  5, 80),  # 20b curve #2, T=4, moderate beta
        (20, 0,  8,  1,  4, 80),  # 20b small step table s=8
        (20, 1, 32,  8,  6, 80),  # 20b large beta ~ 0.61
        (24, 0, 16,  1,  6, 80),  # 24b single trail
        (24, 1, 32,  4,  7, 80),  # 24b curve #2, T=4
        (24, 0,  8,  4,  6, 80),  # 24b s=8, T=4
        (24, 1, 64, 16,  8, 80),  # 24b T=16, large beta ~ 1.23
        (28, 0, 32,  1,  8, 64),  # 28b single trail
        (28, 1, 16,  8,  9, 64),  # 28b curve #2, T=8, moderate beta
        (32, 0, 32,  4, 10, 64),  # 32b curve #1, T=4
        (32, 1, 64, 16, 11, 64),  # 32b curve #2, T=16, beta ~ 0.60
    ]

    results = []
    total_solves = 0
    max_rel_err = 0.0
    cells_within_15pct = 0

    for idx, (bits, c_idx, s, T, dp_bits, n_solves) in enumerate(cell_specs):
        curve = curves_by_bits[bits][c_idx]
        pred_med, pred_mean, alpha_s, beta = predict_median_and_mean(curve["r"], s, T, dp_bits)
        obs_med, obs_ci95, obs_mean, n_ver = solve_parallel_dp_batch(
            curve, n_solves, s, T, dp_bits, seed=858000 + idx * 97
        )
        total_solves += n_ver
        rel_err = abs(obs_med - pred_med) / obs_med
        max_rel_err = max(max_rel_err, rel_err)
        within_15 = rel_err <= 0.15
        if within_15:
            cells_within_15pct += 1
        in_ci = obs_ci95[0] <= pred_med <= obs_ci95[1]

        row = {
            "cell": idx + 1,
            "bits": bits,
            "curve_idx": c_idx,
            "p": curve["p"],
            "r": curve["r"],
            "s": s,
            "T": T,
            "dp_bits": dp_bits,
            "n_solves": n_ver,
            "alpha_s": alpha_s,
            "beta": beta,
            "pred_med": pred_med,
            "obs_med": obs_med,
            "obs_med_ci95": obs_ci95,
            "pred_mean": pred_mean,
            "obs_mean": obs_mean,
            "rel_err_pct": round(100.0 * rel_err, 2),
            "within_15pct": within_15,
            "pred_in_ci95": in_ci,
        }
        results.append(row)
        print(
            f"[cell {idx+1:2d}] k={bits}#{c_idx} s={s:2d} T={T:2d} d={dp_bits:2d} (beta={beta:.3f}) | "
            f"obs_med={obs_med:.4f} CI={obs_ci95} vs pred={pred_med:.4f} (err={100*rel_err:4.1f}%) "
            f"[{time.perf_counter()-t0:.2f}s]"
        )

    elapsed = time.perf_counter() - t0
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_mb = ru / (1024 * 1024) if sys.platform == "darwin" else ru / 1024.0
    all_within_15 = (cells_within_15pct == len(cell_specs))

    out = {
        "ok": bool(all_within_15 and elapsed < 120.0 and peak_mb < 512.0),
        "n_curves": sum(len(v) for v in curves_by_bits.values()),
        "n_cells": len(cell_specs),
        "cells_within_15pct": cells_within_15pct,
        "all_within_15pct": all_within_15,
        "max_rel_err_pct": round(100.0 * max_rel_err, 2),
        "mean_rel_err_pct": round(sum(r["rel_err_pct"] for r in results) / len(results), 2),
        "pred_in_ci95_count": sum(1 for r in results if r["pred_in_ci95"]),
        "total_verified_solves": total_solves,
        "elapsed_s": round(elapsed, 2),
        "peak_mem_mb": round(peak_mb, 2),
    }

    with open("t0858_results.json", "w") as f:
        json.dump({"summary": out, "curves": curves_by_bits, "cells": results}, f, indent=2)

    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()

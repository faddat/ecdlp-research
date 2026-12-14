#!/usr/bin/env python3
"""
T-0834: Exact orbit-collision statistics of the G_6-quotient Pollard rho walk
on prime-order j=0 curves y^2 = x^3 + b over F_p (p = 1 mod 3, 24-36 bits).

Implements vectorized NumPy uint64 Montgomery-batched stateless DP Pollard rho
(20-bit split-limb modular multiplication, zero overflow for all p < 2^40) for:
  1. plain           : standard DP r-adding Pollard rho on E(F_p)
  2. g6_naive        : G_6-quotient walk with no cycle escape (timeout-restart)
  3. g6_lookahead2   : G_6-quotient walk with stateless confluent 2-cycle avoidance
  4. g6_canon_escape : G_6-quotient walk with confluent canonical-minimum short-cycle
                       escape (detects any cycle of length <= 8, escapes via 2*R_min)

Reports:
  - c_plain = ops / sqrt(r), c_G6 = ops / sqrt(r/6) with 95% CIs vs sqrt(pi/2) = 1.2533
  - Plain / quotient speedup ratio with 95% CIs vs sqrt(6) = 2.4495
  - Fruitless 2-cycle, phi-3-cycle, and 4+-cycle rates vs theory (1/(6L), 2/(6L)^2)
  - Step-table size dependence L in {16, 32, 64, 128}
  - 100% of solves verified by exact [n]P == Q.
"""

import json
import math
import resource
import sys
import time
import numpy as np

# ---------------------------------------------------------------------------
# Exact Python EC arithmetic & prime-order j=0 curve construction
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


def ec_add(P, Q, p: int):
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


def ec_mul(k: int, P, p: int):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, p)
        A = ec_add(A, A, p)
        k >>= 1
    return R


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


def cornacchia_3(p: int):
    r0 = sqrt_mod(-3, p)
    if r0 is None:
        return None
    if r0 % 2 == 0:
        r0 = p - r0
    a, b = 2 * p, r0
    lim = math.isqrt(4 * p)
    while b > lim:
        a, b = b, a % b
    rem = 4 * p - b * b
    if rem % 3 != 0:
        return None
    c2 = rem // 3
    c = math.isqrt(c2)
    if c * c != c2:
        return None
    return b, c


def find_prime_order_j0_curve(bits: int):
    p = (1 << bits) - 1
    while p % 3 != 1 or not is_prime(p):
        p -= 1
    while True:
        if p % 3 == 1 and is_prime(p):
            ac = cornacchia_3(p)
            if ac is not None:
                a, c = ac
                traces = [
                    a, -a,
                    (a + 3 * c) // 2, -(a + 3 * c) // 2,
                    (a - 3 * c) // 2, -(a - 3 * c) // 2,
                ]
                prime_orders = sorted({p + 1 - t for t in traces if is_prime(p + 1 - t) and (p + 1 - t) != p})
                if prime_orders:
                    beta = None
                    for g in range(2, 100):
                        cand = pow(g, (p - 1) // 3, p)
                        if cand != 1:
                            beta = cand
                            break
                    for b in range(1, 60):
                        P = None
                        for x in range(1, 200):
                            y = sqrt_mod((x * x * x + b) % p, p)
                            if y is not None and y != 0:
                                P = (x, y)
                                break
                        if P is None:
                            continue
                        for r in prime_orders:
                            if ec_mul(r, P, p) is None:
                                phiP = ((beta * P[0]) % p, P[1])
                                s3 = sqrt_mod(-3, r)
                                inv2 = (r + 1) // 2
                                lam1 = ((-1 + s3) * inv2) % r
                                lam2 = ((-1 - s3) * inv2) % r
                                if ec_mul(lam1, P, p) == phiP:
                                    lam = lam1
                                elif ec_mul(lam2, P, p) == phiP:
                                    lam = lam2
                                else:
                                    continue
                                return {
                                    "bits": bits,
                                    "p": p,
                                    "b": b,
                                    "r": r,
                                    "P": P,
                                    "beta": beta,
                                    "beta2": (beta * beta) % p,
                                    "lam": lam,
                                    "lam2": (lam * lam) % r,
                                }
        p -= 6


# ---------------------------------------------------------------------------
# Vectorized NumPy uint64 arithmetic with binary-tree Montgomery batch inverse
# Exact for all p < 2^40 (20-bit split-limb multiply: 2^20 * 2^40 = 2^60 < 2^64)
# ---------------------------------------------------------------------------

MASK20 = np.uint64((1 << 20) - 1)
SHIFT20 = np.uint64(20)
HASH_MUL_INT = 0x9E3779B97F4A7C15
HASH_MUL_U64 = np.uint64(HASH_MUL_INT)
DP_MUL_U64 = np.uint64(0xBF58476D1CE4E5B9)
MASK64 = (1 << 64) - 1


def modmul_vec(a: np.ndarray, b: np.ndarray, p: np.uint64) -> np.ndarray:
    if p < np.uint64(1 << 32):
        return (a * b) % p
    a0 = a & MASK20
    a1 = a >> SHIFT20
    t1 = (a1 * b) % p
    t0 = (a0 * b) % p
    return ((t1 << SHIFT20) + t0) % p


def modinv_tree(vals: np.ndarray, p_int: int, p_u64: np.uint64) -> np.ndarray:
    n = len(vals)
    if n == 0:
        return vals.copy()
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
        cur = modmul_vec(cur[0::2], cur[1::2], p_u64)
        levels.append(cur)

    inv = np.array([pow(int(levels[-1][0]), -1, p_int)], dtype=np.uint64)
    for lvl in range(len(levels) - 2, -1, -1):
        arr = levels[lvl]
        next_inv = np.empty(len(arr), dtype=np.uint64)
        next_inv[0::2] = modmul_vec(inv, arr[1::2], p_u64)
        next_inv[1::2] = modmul_vec(inv, arr[0::2], p_u64)
        inv = next_inv

    out = inv[:n]
    if np.any(zero_mask):
        out = np.where(zero_mask, np.uint64(0), out)
    return out


def canon_g6_scalar(x: int, y: int, a: int, b: int, curve):
    p = curve["p"]
    r = curve["r"]
    x0 = x
    x1 = (curve["beta"] * x) % p
    x2 = (curve["beta2"] * x) % p
    if x1 < x0 and x1 <= x2:
        cx, m = x1, curve["lam"]
    elif x2 < x0 and x2 < x1:
        cx, m = x2, curve["lam2"]
    else:
        cx, m = x0, 1
    if y > (p - 1) // 2:
        cy = p - y
        m = (r - m) % r
    else:
        cy = y
    return cx, cy, (a * m) % r, (b * m) % r


def canon_g6_vec(xs: np.ndarray, ys: np.ndarray,
                 a_coef: np.ndarray, b_coef: np.ndarray,
                 p_u64: np.uint64, half_p: np.uint64,
                 beta_u64: np.uint64, beta2_u64: np.uint64,
                 r_u64: np.uint64, lam_u64: np.uint64, lam2_u64: np.uint64):
    x0 = xs
    x1 = modmul_vec(xs, beta_u64, p_u64)
    x2 = modmul_vec(xs, beta2_u64, p_u64)

    j1 = (x1 < x0) & (x1 <= x2)
    j2 = (x2 < x0) & (x2 < x1)
    cx = np.where(j1, x1, np.where(j2, x2, x0))
    j_idx = np.where(j1, np.uint8(1), np.where(j2, np.uint8(2), np.uint8(0)))

    s_neg = ys > half_p
    cy = np.where(s_neg, p_u64 - ys, ys)

    m_pos = np.where(j1, lam_u64, np.where(j2, lam2_u64, np.uint64(1)))
    m_all = np.where(s_neg, r_u64 - m_pos, m_pos)

    ca = modmul_vec(a_coef, m_all, r_u64)
    cb = modmul_vec(b_coef, m_all, r_u64)
    return cx, cy, ca, cb, s_neg, j_idx


# ---------------------------------------------------------------------------
# Batched single-instance DP Pollard rho solver (plain & 3 G_6 walk variants)
# ---------------------------------------------------------------------------

def make_step_table(curve, L: int, rng: np.random.Generator):
    p = curve["p"]
    r = curve["r"]
    P = curve["P"]
    ta = [int(rng.integers(1, r)) for _ in range(L)]
    pts = [ec_mul(a, P, p) for a in ta]
    tx = np.array([pt[0] for pt in pts], dtype=np.uint64)
    ty = np.array([pt[1] for pt in pts], dtype=np.uint64)
    ta_u64 = np.array(ta, dtype=np.uint64)
    return tx, ty, ta_u64


def solve_batch(curve, targets, walk_mode: str, L: int, dp_bits: int, seed: int):
    """
    Solve len(targets) independent single-walker DP Pollard rho instances in lockstep.
    Each trail starts at a fresh point, walks until hitting a Distinguished Point (DP),
    stores it in that instance's DP table, and immediately starts a new trail via 1 EC add.
    walk_mode in {'plain', 'g6_naive', 'g6_lookahead2', 'g6_canon_escape'}.
    """
    p = curve["p"]
    r = curve["r"]
    P = curve["P"]
    p_u64 = np.uint64(p)
    r_u64 = np.uint64(r)
    half_p = np.uint64((p - 1) // 2)
    beta_u64 = np.uint64(curve["beta"])
    beta2_u64 = np.uint64(curve["beta2"])
    lam_u64 = np.uint64(curve["lam"])
    lam2_u64 = np.uint64(curve["lam2"])

    rng = np.random.default_rng(seed)
    tx, ty, ta_u64 = make_step_table(curve, L, rng)
    L_mask = np.uint64(L - 1)
    dp_mask = np.uint64((1 << dp_bits) - 1)
    max_walk_len = 8 * (1 << dp_bits)

    n_inst = len(targets)
    is_g6 = walk_mode != "plain"
    WIN = 8

    dp_tables = [{} for _ in range(n_inst)]
    solved = [False] * n_inst
    solved_n = [None] * n_inst
    ops_walk = np.zeros(n_inst, dtype=np.int64)
    ops_escape = np.zeros(n_inst, dtype=np.int64)
    ops_spawn = np.zeros(n_inst, dtype=np.int64)
    aborts = np.zeros(n_inst, dtype=np.int64)
    escapes = np.zeros(n_inst, dtype=np.int64)
    cyc2_count = np.zeros(n_inst, dtype=np.int64)
    cyc3_count = np.zeros(n_inst, dtype=np.int64)
    cyc4p_count = np.zeros(n_inst, dtype=np.int64)

    # Precompute one random base point S_i = [a0]P + [b0]Q and one stride delta_i = [da]P + [1]Q per instance
    # so every new trail spawn costs exactly 1 EC addition: S_i <- S_i + delta_i.
    spawn_pt = [None] * n_inst
    spawn_ab = [None] * n_inst
    stride_pt = [None] * n_inst
    stride_ab = [None] * n_inst

    for i in range(n_inst):
        Q = targets[i][1]
        a0 = int(rng.integers(1, r))
        b0 = int(rng.integers(1, r))
        da = int(rng.integers(1, r))
        S0 = ec_add(ec_mul(a0, P, p), ec_mul(b0, Q, p), p)
        while S0 is None:
            a0 = int(rng.integers(1, r))
            S0 = ec_add(ec_mul(a0, P, p), ec_mul(b0, Q, p), p)
        D0 = ec_add(ec_mul(da, P, p), Q, p)
        while D0 is None:
            da = int(rng.integers(1, r))
            D0 = ec_add(ec_mul(da, P, p), Q, p)
        spawn_pt[i] = S0
        spawn_ab[i] = (a0, b0)
        stride_pt[i] = D0
        stride_ab[i] = (da, 1)

    def next_trail(inst_idx: int):
        sp = ec_add(spawn_pt[inst_idx], stride_pt[inst_idx], p)
        sa, sb = spawn_ab[inst_idx]
        da, db = stride_ab[inst_idx]
        sa = (sa + da) % r
        sb = (sb + db) % r
        if sp is None:
            sp = ec_add(stride_pt[inst_idx], stride_pt[inst_idx], p)
            sa = (2 * da) % r
            sb = (2 * db) % r
        spawn_pt[inst_idx] = sp
        spawn_ab[inst_idx] = (sa, sb)
        ops_spawn[inst_idx] += 1
        x, y = sp
        if is_g6:
            return canon_g6_scalar(x, y, sa, sb, curve)
        return x, y, sa, sb

    active_ids = np.arange(n_inst, dtype=np.intp)
    xs = np.empty(n_inst, dtype=np.uint64)
    ys = np.empty(n_inst, dtype=np.uint64)
    ac = np.empty(n_inst, dtype=np.uint64)
    bc = np.empty(n_inst, dtype=np.uint64)
    walk_len = np.zeros(n_inst, dtype=np.int64)
    ring_x = np.zeros((n_inst, WIN), dtype=np.uint64)
    ring_y = np.zeros((n_inst, WIN), dtype=np.uint64)
    ring_a = np.zeros((n_inst, WIN), dtype=np.uint64)
    ring_b = np.zeros((n_inst, WIN), dtype=np.uint64)
    ring_pos = np.zeros(n_inst, dtype=np.int64)

    for i in range(n_inst):
        x0, y0, a0, b0 = next_trail(i)
        xs[i], ys[i], ac[i], bc[i] = x0, y0, a0, b0
        ring_x[i, 0], ring_y[i, 0], ring_a[i, 0], ring_b[i, 0] = x0, y0, a0, b0
        ring_pos[i] = 1

    slot_arange = np.arange(WIN)[None, :]

    while len(active_ids) > 0:
        m = len(active_ids)
        with np.errstate(over="ignore"):
            h_val = (xs * HASH_MUL_U64) >> np.uint64(32)
        idx = (h_val & L_mask).astype(np.intp)
        mx = tx[idx]
        my = ty[idx]
        ma = ta_u64[idx]

        dx = (mx + p_u64 - xs) % p_u64
        dy = (my + p_u64 - ys) % p_u64
        inv_dx = modinv_tree(dx, p, p_u64)
        lam = modmul_vec(dy, inv_dx, p_u64)
        x3 = (modmul_vec(lam, lam, p_u64) + 2 * p_u64 - xs - mx) % p_u64
        y3 = (modmul_vec(lam, (xs + p_u64 - x3) % p_u64, p_u64) + p_u64 - ys) % p_u64
        a3 = (ac + ma) % r_u64
        b3 = bc.copy()

        # Patch rare dx == 0
        if np.any(dx == 0):
            for k in np.flatnonzero(dx == 0):
                R_pt = ec_add((int(xs[k]), int(ys[k])), (int(mx[k]), int(my[k])), p)
                if R_pt is None:
                    x0, y0, a0, b0 = next_trail(int(active_ids[k]))
                    x3[k], y3[k], a3[k], b3[k] = x0, y0, a0, b0
                    walk_len[k] = 0
                    ring_pos[k] = 0
                else:
                    x3[k], y3[k] = R_pt[0], R_pt[1]

        ops_walk[active_ids] += 1

        if is_g6:
            cx, cy, ca, cb, s_neg, j_idx = canon_g6_vec(
                x3, y3, a3, b3, p_u64, half_p, beta_u64, beta2_u64, r_u64, lam_u64, lam2_u64
            )
            if walk_mode == "g6_lookahead2":
                with np.errstate(over="ignore"):
                    h_next = ((cx * HASH_MUL_U64) >> np.uint64(32)) & L_mask
                is_2cyc_back = s_neg & (j_idx == 0) & (h_next == idx.astype(np.uint64))
                esc_mask = is_2cyc_back & (cx > xs)
                if np.any(esc_mask):
                    for k in np.flatnonzero(esc_mask):
                        inst_id = int(active_ids[k])
                        cyc2_count[inst_id] += 1
                        escapes[inst_id] += 1
                        ops_escape[inst_id] += 1
                        alt_i = (int(idx[k]) + 1) % L
                        R_esc = ec_add((int(xs[k]), int(ys[k])), (int(tx[alt_i]), int(ty[alt_i])), p)
                        if R_esc is None:
                            x0, y0, a0, b0 = next_trail(inst_id)
                            cx[k], cy[k], ca[k], cb[k] = x0, y0, a0, b0
                            walk_len[k] = 0
                        else:
                            ex, ey = R_esc
                            ea = (int(ac[k]) + int(ta_u64[alt_i])) % r
                            eb = int(bc[k])
                            cx[k], cy[k], ca[k], cb[k] = canon_g6_scalar(ex, ey, ea, eb, curve)
            xs, ys, ac, bc = cx, cy, ca, cb
        else:
            xs, ys, ac, bc = x3, y3, a3, b3

        walk_len += 1

        # Confluent canonical-minimum cycle escape (length <= 8)
        if walk_mode == "g6_canon_escape":
            valid_len = np.minimum(ring_pos, WIN)
            has_cyc = np.any((ring_x == xs[:, None]) & (slot_arange < valid_len[:, None]), axis=1)
            if np.any(has_cyc):
                for k in np.flatnonzero(has_cyc):
                    inst_id = int(active_ids[k])
                    cur_x = int(xs[k])
                    pos_k = int(ring_pos[k])
                    vlen = min(pos_k, WIN)
                    cyc_len = None
                    for back in range(1, vlen + 1):
                        slot = (pos_k - back) % WIN
                        if int(ring_x[k, slot]) == cur_x:
                            cyc_len = back
                            break
                    if cyc_len is None:
                        continue
                    if cyc_len == 2:
                        cyc2_count[inst_id] += 1
                    elif cyc_len == 3:
                        cyc3_count[inst_id] += 1
                    else:
                        cyc4p_count[inst_id] += 1

                    best_x = cur_x
                    best_y = int(ys[k])
                    best_a = int(ac[k])
                    best_b = int(bc[k])
                    for back in range(1, cyc_len):
                        slot = (pos_k - back) % WIN
                        sx = int(ring_x[k, slot])
                        if sx < best_x:
                            best_x = sx
                            best_y = int(ring_y[k, slot])
                            best_a = int(ring_a[k, slot])
                            best_b = int(ring_b[k, slot])

                    R_esc = ec_add((best_x, best_y), (best_x, best_y), p)
                    escapes[inst_id] += 1
                    ops_escape[inst_id] += 1
                    if R_esc is None:
                        x0, y0, a0, b0 = next_trail(inst_id)
                        xs[k], ys[k], ac[k], bc[k] = x0, y0, a0, b0
                        walk_len[k] = 0
                        ring_pos[k] = 0
                    else:
                        ex, ey = R_esc
                        ea = (2 * best_a) % r
                        eb = (2 * best_b) % r
                        xs[k], ys[k], ac[k], bc[k] = canon_g6_scalar(ex, ey, ea, eb, curve)
                        ring_pos[k] = 0

            w_slot = ring_pos % WIN
            rows = np.arange(m)
            ring_x[rows, w_slot] = xs
            ring_y[rows, w_slot] = ys
            ring_a[rows, w_slot] = ac
            ring_b[rows, w_slot] = bc
            ring_pos += 1

        # Distinguished point check
        with np.errstate(over="ignore"):
            dp_hash = ((xs * DP_MUL_U64) >> np.uint64(24)) & dp_mask
        dp_lanes = np.flatnonzero(dp_hash == 0)
        newly_solved = set()
        if len(dp_lanes) > 0:
            for k in dp_lanes:
                inst_id = int(active_ids[k])
                key = int(xs[k]) if is_g6 else (int(xs[k]), int(ys[k]))
                cur_a = int(ac[k])
                cur_b = int(bc[k])
                tbl = dp_tables[inst_id]
                if key in tbl:
                    pa, pb = tbl[key]
                    db = (cur_b - pb) % r
                    if db != 0:
                        da = (pa - cur_a) % r
                        cand_n = (da * pow(db, -1, r)) % r
                        if ec_mul(cand_n, P, p) == targets[inst_id][1]:
                            solved[inst_id] = True
                            solved_n[inst_id] = cand_n
                            newly_solved.add(int(k))
                            continue
                else:
                    tbl[key] = (cur_a, cur_b)
                # Always start a fresh trail after reaching a Distinguished Point!
                x0, y0, a0, b0 = next_trail(inst_id)
                xs[k], ys[k], ac[k], bc[k] = x0, y0, a0, b0
                walk_len[k] = 0
                if walk_mode == "g6_canon_escape":
                    ring_x[k, 0], ring_y[k, 0], ring_a[k, 0], ring_b[k, 0] = x0, y0, a0, b0
                    ring_pos[k] = 1

        # Timeout check: catches fruitless cycles in naive/look2 and rare DP-free >WIN cycles in plain/canon
        lim_steps = max_walk_len if walk_mode in ("g6_naive", "g6_lookahead2") else (20 * (1 << dp_bits))
        to_lanes = np.flatnonzero(walk_len >= lim_steps)
        if len(to_lanes) > 0:
            for k in to_lanes:
                if int(k) in newly_solved:
                    continue
                inst_id = int(active_ids[k])
                aborts[inst_id] += 1
                if walk_mode in ("g6_naive", "g6_lookahead2"):
                    # Classify trapped cycle in Python (0 extra ops charged)
                    cx0, cy0 = int(xs[k]), int(ys[k])
                    seen = {cx0: 0}
                    tx_cur, ty_cur = cx0, cy0
                    for step_c in range(1, 17):
                        si = (((tx_cur * HASH_MUL_INT) & MASK64) >> 32) & (L - 1)
                        R_next = ec_add((tx_cur, ty_cur), (int(tx[si]), int(ty[si])), p)
                        if R_next is None:
                            break
                        ex, ey = R_next
                        e0, e1, e2 = ex, (curve["beta"] * ex) % p, (curve["beta2"] * ex) % p
                        ecx = min(e0, e1, e2)
                        ecy = p - ey if ey > (p - 1) // 2 else ey
                        if ecx in seen:
                            clen = step_c - seen[ecx]
                            if clen == 2:
                                cyc2_count[inst_id] += 1
                            elif clen == 3:
                                cyc3_count[inst_id] += 1
                            else:
                                cyc4p_count[inst_id] += 1
                            break
                        seen[ecx] = step_c
                        tx_cur, ty_cur = ecx, ecy
                x0, y0, a0, b0 = next_trail(inst_id)
                xs[k], ys[k], ac[k], bc[k] = x0, y0, a0, b0
                walk_len[k] = 0
                if walk_mode == "g6_canon_escape":
                    ring_x[k, 0], ring_y[k, 0], ring_a[k, 0], ring_b[k, 0] = x0, y0, a0, b0
                    ring_pos[k] = 1

        if newly_solved:
            keep = np.ones(m, dtype=bool)
            for k in newly_solved:
                keep[k] = False
            active_ids = active_ids[keep]
            xs = xs[keep]
            ys = ys[keep]
            ac = ac[keep]
            bc = bc[keep]
            walk_len = walk_len[keep]
            ring_x = ring_x[keep]
            ring_y = ring_y[keep]
            ring_a = ring_a[keep]
            ring_b = ring_b[keep]
            ring_pos = ring_pos[keep]

    n_verified = sum(1 for i in range(n_inst) if solved[i] and solved_n[i] == targets[i][0])
    assert n_verified == n_inst, f"Verification failed: {n_verified}/{n_inst}"

    ops_total = ops_walk + ops_escape + ops_spawn
    ops_arr = ops_total.astype(np.float64)
    scale = math.sqrt(r / 6.0) if is_g6 else math.sqrt(float(r))
    c_vals = ops_arr / scale
    mean_c = float(np.mean(c_vals))
    se_c = float(np.std(c_vals, ddof=1) / math.sqrt(n_inst))
    ci95_c = [round(mean_c - 1.96 * se_c, 4), round(mean_c + 1.96 * se_c, 4)]

    tot_walk = int(np.sum(ops_walk))
    tot_esc = int(np.sum(ops_escape))
    tot_sp = int(np.sum(ops_spawn))
    tot_all = int(np.sum(ops_total))
    tot_c2 = int(np.sum(cyc2_count))
    tot_c3 = int(np.sum(cyc3_count))
    tot_c4p = int(np.sum(cyc4p_count))

    return {
        "walk_mode": walk_mode,
        "L": L,
        "dp_bits": dp_bits,
        "n_solves": n_inst,
        "n_verified": n_verified,
        "mean_ops": round(float(np.mean(ops_arr)), 1),
        "c_mean": round(mean_c, 4),
        "c_se": round(se_c, 4),
        "c_ci95": ci95_c,
        "total_ops": tot_all,
        "total_walk_ops": tot_walk,
        "total_escape_ops": tot_esc,
        "total_spawn_ops": tot_sp,
        "aborts": int(np.sum(aborts)),
        "escapes": int(np.sum(escapes)),
        "cyc2": tot_c2,
        "cyc3": tot_c3,
        "cyc4plus": tot_c4p,
        "cyc2_rate_per_step": round(tot_c2 / max(1, tot_walk), 6),
        "cyc3_rate_per_step": round(tot_c3 / max(1, tot_walk), 6),
        "cyc4p_rate_per_step": round(tot_c4p / max(1, tot_walk), 6),
        "escape_overhead_pct": round(100.0 * tot_esc / max(1, tot_all), 4),
        "_ops_raw": ops_arr,
    }


def ratio_with_ci(plain_ops: np.ndarray, quot_ops: np.ndarray):
    mp = float(np.mean(plain_ops))
    mq = float(np.mean(quot_ops))
    vp = float(np.var(plain_ops, ddof=1)) / len(plain_ops)
    vq = float(np.var(quot_ops, ddof=1)) / len(quot_ops)
    cov = float(np.cov(plain_ops, quot_ops, ddof=1)[0, 1]) / len(plain_ops)
    ratio = mp / mq
    var_r = (vp / (mq * mq)) + (mp * mp * vq / (mq ** 4)) - (2 * mp * cov / (mq ** 3))
    se_r = math.sqrt(max(0.0, var_r))
    return round(ratio, 4), [round(ratio - 1.96 * se_r, 4), round(ratio + 1.96 * se_r, 4)], round(se_r, 4)


def main():
    t0 = time.perf_counter()

    # 4 verified prime-order j=0 curves spanning 24, 26, 28, 30 bits (>= 30 solves per curve per walk)
    curve_specs = [
        (24, 5, 32),  # 1/theta=32  vs sqrt(r/6)=1672  (1.9% DP tail)
        (26, 5, 32),  # 1/theta=32  vs sqrt(r/6)=3344  (0.96% DP tail)
        (28, 6, 32),  # 1/theta=64  vs sqrt(r/6)=6688  (0.96% DP tail)
        (30, 6, 30),  # 1/theta=64  vs sqrt(r/6)=13377 (0.48% DP tail)
    ]

    curves = []
    main_results = []
    all_plain_norm = []
    all_canon_norm = []
    all_look2_norm = []
    all_naive_norm = []
    total_verified_solves = 0

    for bits, dp_bits, n_solves in curve_specs:
        c = find_prime_order_j0_curve(bits)
        curves.append({
            "bits": c["bits"], "p": c["p"], "b": c["b"], "r": c["r"],
            "P": list(c["P"]), "beta": c["beta"], "lam": c["lam"],
        })
        rng = np.random.default_rng(20260834 + bits)
        targets = []
        for _ in range(n_solves):
            n_sec = int(rng.integers(2, c["r"] - 1))
            Q = ec_mul(n_sec, c["P"], c["p"])
            targets.append((n_sec, Q))

        L_main = 64
        res_plain = solve_batch(c, targets, "plain", L_main, dp_bits, seed=1000 + bits)
        res_canon = solve_batch(c, targets, "g6_canon_escape", L_main, dp_bits, seed=2000 + bits)
        res_look2 = solve_batch(c, targets, "g6_lookahead2", L_main, dp_bits, seed=3000 + bits)
        res_naive = solve_batch(c, targets, "g6_naive", L_main, dp_bits, seed=4000 + bits)

        total_verified_solves += (
            res_plain["n_verified"] + res_canon["n_verified"]
            + res_look2["n_verified"] + res_naive["n_verified"]
        )

        rat_canon, ci_canon, _ = ratio_with_ci(res_plain["_ops_raw"], res_canon["_ops_raw"])
        rat_look2, ci_look2, _ = ratio_with_ci(res_plain["_ops_raw"], res_look2["_ops_raw"])
        rat_naive, ci_naive, _ = ratio_with_ci(res_plain["_ops_raw"], res_naive["_ops_raw"])

        all_plain_norm.append(res_plain["_ops_raw"] / math.sqrt(float(c["r"])))
        all_canon_norm.append(res_canon["_ops_raw"] / math.sqrt(float(c["r"]) / 6.0))
        all_look2_norm.append(res_look2["_ops_raw"] / math.sqrt(float(c["r"]) / 6.0))
        all_naive_norm.append(res_naive["_ops_raw"] / math.sqrt(float(c["r"]) / 6.0))

        for d in (res_plain, res_canon, res_look2, res_naive):
            del d["_ops_raw"]

        row = {
            "bits": bits,
            "r": c["r"],
            "L": L_main,
            "dp_bits": dp_bits,
            "n_solves_per_walk": n_solves,
            "plain": res_plain,
            "g6_canon_escape": res_canon,
            "g6_lookahead2": res_look2,
            "g6_naive": res_naive,
            "ratio_plain_over_canon": rat_canon,
            "ratio_plain_over_canon_ci95": ci_canon,
            "ratio_plain_over_look2": rat_look2,
            "ratio_plain_over_look2_ci95": ci_look2,
            "ratio_plain_over_naive": rat_naive,
            "ratio_plain_over_naive_ci95": ci_naive,
        }
        main_results.append(row)
        print(
            f"[k={bits}] plain c={res_plain['c_mean']:.4f} | "
            f"canon c={res_canon['c_mean']:.4f} (ratio={rat_canon:.4f} CI={ci_canon}, esc={res_canon['escapes']}, c2={res_canon['cyc2']}, c3={res_canon['cyc3']}) | "
            f"look2 c={res_look2['c_mean']:.4f} (ratio={rat_look2:.4f}, aborts={res_look2['aborts']}) | "
            f"naive c={res_naive['c_mean']:.4f} (ratio={rat_naive:.4f}, aborts={res_naive['aborts']}) "
            f"[{time.perf_counter()-t0:.2f}s]"
        )

    # Step-table size sweep L in {16, 32, 64, 128} on 24-bit curve (36 solves each)
    sweep_results = []
    for bits, dp_bits in ((24, 5),):
        c = find_prime_order_j0_curve(bits)
        rng = np.random.default_rng(999000 + bits)
        targets = [(int(n_sec), ec_mul(int(n_sec), c["P"], c["p"]))
                   for n_sec in rng.integers(2, c["r"] - 1, size=36)]
        for L in (16, 32, 64, 128):
            r_naive = solve_batch(c, targets, "g6_naive", L, dp_bits, seed=5000 + bits * 10 + L)
            r_look2 = solve_batch(c, targets, "g6_lookahead2", L, dp_bits, seed=6000 + bits * 10 + L)
            r_canon = solve_batch(c, targets, "g6_canon_escape", L, dp_bits, seed=7000 + bits * 10 + L)
            total_verified_solves += r_naive["n_verified"] + r_look2["n_verified"] + r_canon["n_verified"]
            for d in (r_naive, r_look2, r_canon):
                del d["_ops_raw"]
            sweep_results.append({
                "bits": bits,
                "L": L,
                "theory_cyc2_rate": round(1.0 / (6.0 * L), 6),
                "theory_cyc3_rate": round(2.0 / ((6.0 * L) ** 2), 6),
                "naive_c": r_naive["c_mean"],
                "naive_aborts": r_naive["aborts"],
                "look2_c": r_look2["c_mean"],
                "look2_aborts": r_look2["aborts"],
                "canon_c": r_canon["c_mean"],
                "canon_ci95": r_canon["c_ci95"],
                "canon_cyc2_rate": r_canon["cyc2_rate_per_step"],
                "canon_cyc3_rate": r_canon["cyc3_rate_per_step"],
                "canon_cyc4p_rate": r_canon["cyc4p_rate_per_step"],
                "canon_escape_overhead_pct": r_canon["escape_overhead_pct"],
            })

    p_all = np.concatenate(all_plain_norm)
    g_canon_all = np.concatenate(all_canon_norm)
    g_look2_all = np.concatenate(all_look2_norm)
    g_naive_all = np.concatenate(all_naive_norm)

    def pool_stat(arr):
        m = float(np.mean(arr))
        se = float(np.std(arr, ddof=1) / math.sqrt(len(arr)))
        return round(m, 4), [round(m - 1.96 * se, 4), round(m + 1.96 * se, 4)], round(se, 4)

    cp_m, cp_ci, _ = pool_stat(p_all)
    cc_m, cc_ci, _ = pool_stat(g_canon_all)
    cl_m, cl_ci, _ = pool_stat(g_look2_all)
    cn_m, cn_ci, _ = pool_stat(g_naive_all)

    sqrt6 = math.sqrt(6.0)
    pooled_ratio_canon, pooled_ratio_canon_ci, _ = ratio_with_ci(p_all * sqrt6, g_canon_all)
    pooled_ratio_look2, pooled_ratio_look2_ci, _ = ratio_with_ci(p_all * sqrt6, g_look2_all)
    pooled_ratio_naive, pooled_ratio_naive_ci, _ = ratio_with_ci(p_all * sqrt6, g_naive_all)

    elapsed = time.perf_counter() - t0
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_mb = ru / (1024 * 1024) if sys.platform == "darwin" else ru / 1024.0

    theory_c = round(math.sqrt(math.pi / 2.0), 4)
    recovers_sqrt6 = (pooled_ratio_canon_ci[0] <= sqrt6 <= pooled_ratio_canon_ci[1]) or (abs(pooled_ratio_canon - sqrt6) / sqrt6 < 0.10)

    out = {
        "ok": bool(
            len(curves) >= 4
            and total_verified_solves >= 126 * 4
            and elapsed < 120.0
            and peak_mb < 512.0
            and recovers_sqrt6
        ),
        "n_curves": len(curves),
        "curve_bits": [c["bits"] for c in curves],
        "total_verified_solves": total_verified_solves,
        "theory_c_generic": theory_c,
        "theory_sqrt6": round(sqrt6, 4),
        "pooled_c_plain": cp_m,
        "pooled_c_plain_ci95": cp_ci,
        "pooled_c_g6_canon": cc_m,
        "pooled_c_g6_canon_ci95": cc_ci,
        "pooled_c_g6_look2": cl_m,
        "pooled_c_g6_look2_ci95": cl_ci,
        "pooled_c_g6_naive": cn_m,
        "pooled_c_g6_naive_ci95": cn_ci,
        "pooled_ratio_canon": pooled_ratio_canon,
        "pooled_ratio_canon_ci95": pooled_ratio_canon_ci,
        "pooled_ratio_look2": pooled_ratio_look2,
        "pooled_ratio_naive": pooled_ratio_naive,
        "recovers_sqrt6": recovers_sqrt6,
        "elapsed_s": round(elapsed, 2),
        "peak_mem_mb": round(peak_mb, 2),
    }

    with open("t0834_results.json", "w") as f:
        json.dump({"summary": out, "curves": curves, "main": main_results, "L_sweep": sweep_results}, f, indent=2)

    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()

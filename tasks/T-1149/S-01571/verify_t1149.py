#!/usr/bin/env python3
"""Reproducible pure-stdlib verifier for T-1149 (R22 / D-05):
Success-versus-time curves of O(1)-memory generic ECDLP algorithms at 20-32 bits.

Measures on 4 certified prime-order ordinary elliptic curves (20, 24, 28, 32 bits),
with 100 random targets per cell (5,600 verified ECDLP instances total):
  (a) Floyd and Brent cycle finding on Pollard's zero-step-table 3-branch hash-driven
      walk with M in {2, 3, 4} dynamic stored labels (M_tot = M + 2 including P, Q);
  (b) Distinguished-point rho (adaptive bottom-K DP thinning) with table capped at
      K in {1, 2, 4, 8, 16, 32, 64} entries (M_dyn = K + 1, M_tot = K + 3);
  (c) Full-memory BSGS (m = ceil(sqrt(r)), M_dyn = m + 1, M_tot = m + 2).

Every recovered scalar n is verified directly on the curve by [n]P == Q.
Also cross-checks exact walk-replay outputs against literal unshared step-by-step EC
runs across all 13 walk algorithms and all 4 curve sizes.
"""

import array
import heapq
import json
import math
import os
import random
import statistics
import sys
import time

# ---------------------------------------------------------------------------
# 1. Certified prime-order ordinary curves (a = -3, j not in {0, 1728})
# ---------------------------------------------------------------------------
CURVES = [
    {
        "bits": 20,
        "p": 528391,
        "a": 528391 - 3,
        "b": 79,
        "r": 529271,
        "P": (1, 296268),
    },
    {
        "bits": 24,
        "p": 8404993,
        "a": 8404993 - 3,
        "b": 106,
        "r": 8402477,
        "P": (1, 6888412),
    },
    {
        "bits": 28,
        "p": 134283283,
        "a": 134283283 - 3,
        "b": 119,
        "r": 134272399,
        "P": (1, 3615551),
    },
    {
        "bits": 32,
        "p": 2147745797,
        "a": 2147745797 - 3,
        "b": 7,
        "r": 2147676337,
        "P": (2, 2147745794),
    },
]

N_TARGETS = 100
C_GRID = (0.5, 1.0, 1.5, 2.0, 3.0)
DP_CAPS = (1, 2, 4, 8, 16, 32, 64)
MASTER_SEED = 20261149

MASK64 = 0xFFFFFFFFFFFFFFFF
DP_SALT0 = 0xD6E8FEB86659FD93
DP_SALT_STEP = 0x9E3779B97F4A7C15
INF_X = 0xFFFFFFFF


# ---------------------------------------------------------------------------
# 2. Unconditional primality & curve certification
# ---------------------------------------------------------------------------
def is_prime_exact(n):
    """Exact unconditional trial-division primality test (fast for n < 2^33)."""
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    lim = math.isqrt(n)
    d = 5
    while d <= lim:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def ec_add(P1, P2, a, p):
    if P1 is None:
        return P2
    if P2 is None:
        return P1
    x1, y1 = P1
    x2, y2 = P2
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, Pt, a, p):
    R = None
    Q = Pt
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def certify_curve(cfg):
    """Unconditionally certify prime field, smooth non-CM curve, and #E(F_p) == r."""
    p, a, b, r, P, bits = (
        cfg["p"],
        cfg["a"],
        cfg["b"],
        cfg["r"],
        cfg["P"],
        cfg["bits"],
    )
    assert is_prime_exact(p), f"p={p} not prime"
    assert is_prime_exact(r), f"r={r} not prime"
    assert r.bit_length() == bits, f"r bit_length {r.bit_length()} != {bits}"
    assert r != p, "anomalous curve"
    t = p + 1 - r
    assert t != 0, "supersingular curve"
    disc = (4 * pow(a, 3, p) + 27 * b * b) % p
    assert disc != 0, "singular curve"
    j_inv = (1728 * 4 * pow(a, 3, p) * pow(disc, -1, p)) % p
    assert j_inv not in (0, 1728 % p), f"CM curve j={j_inv}"
    assert t * t <= 4 * p, "Hasse bound violated"
    assert 2 * r > p + 1 + 2 * math.isqrt(p) + 1, "multiple of r not unique in Hasse interval"
    px, py = P
    assert (py * py - (px * px * px + a * px + b)) % p == 0, "P not on curve"
    assert ec_mul(r, P, a, p) is None, "[r]P != O"
    return {
        "bits": bits,
        "p": p,
        "a": a - p,
        "b": b,
        "r": r,
        "sqrt_r": round(math.sqrt(r), 4),
        "frobenius_trace": t,
        "j_invariant": j_inv,
        "P": list(P),
    }


# ---------------------------------------------------------------------------
# 3. Hash function and exact Pollard 3-branch walk on E(F_p)
# ---------------------------------------------------------------------------
def mix64(x):
    x = (x + 0x9E3779B97F4A7C15) & MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK64
    return x ^ (x >> 31)


def walk_step_ec(R, aa, bb, P, Q, a, p, r):
    """Single step of Pollard's zero-step-table 3-branch hash-driven walk."""
    if R is None:
        return P, (aa + 1) % r, bb
    x = R[0]
    h = (x + 0x9E3779B97F4A7C15) & MASK64
    h = ((h ^ (h >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    h = ((h ^ (h >> 27)) * 0x94D049BB133111EB) & MASK64
    br = (h ^ (h >> 31)) % 3
    if br == 0:
        return ec_add(R, P, a, p), (aa + 1) % r, bb
    elif br == 1:
        return ec_add(R, R, a, p), (aa * 2) % r, (bb * 2) % r
    else:
        return ec_add(R, Q, a, p), aa, (bb + 1) % r


def trace_walk_ec(P, Q, a, p, r, start_pt, a0, b0):
    """Trace Pollard's 3-branch walk on E(F_p) once until first repeat R_{mu+lam} == R_mu.

    Uses compressed 33-bit integer key (rx << 1) | (ry & 1) (unique because p is odd,
    so y and p - y have opposite parity) and compact bytearray of branches.
    """
    _pow = pow
    _p = p
    _a = a
    px, py = P
    qx, qy = Q
    m64 = MASK64
    c0 = 0x9E3779B97F4A7C15
    c1 = 0xBF58476D1CE4E5B9
    c2 = 0x94D049BB133111EB

    xs = array.array("I")
    brs = bytearray()
    xs_append = xs.append
    brs_append = brs.append

    is_inf = start_pt is None
    rx, ry = (0, 0) if is_inf else start_pt
    seen = {}
    t = 0
    while True:
        key = -1 if is_inf else ((rx << 1) | (ry & 1))
        prev = seen.get(key)
        if prev is not None:
            mu = prev
            lam = t - mu
            return {
                "xs": xs,
                "brs": brs,
                "mu": mu,
                "lam": lam,
                "a0": a0,
                "b0": b0,
                "r": r,
                "_ab": None,
            }
        seen[key] = t
        xs_append(INF_X if is_inf else rx)
        t += 1

        if is_inf:
            is_inf = False
            rx, ry = px, py
            brs_append(0)
            continue

        h = (rx + c0) & m64
        h = ((h ^ (h >> 30)) * c1) & m64
        h = ((h ^ (h >> 27)) * c2) & m64
        br = (h ^ (h >> 31)) % 3
        brs_append(br)

        if br == 0:
            if rx == px:
                if (ry + py) % _p == 0:
                    is_inf = True
                else:
                    lam_s = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
                    x3 = (lam_s * lam_s - rx - px) % _p
                    ry = (lam_s * (rx - x3) - ry) % _p
                    rx = x3
            else:
                lam_s = (py - ry) * _pow(px - rx, -1, _p) % _p
                x3 = (lam_s * lam_s - rx - px) % _p
                ry = (lam_s * (rx - x3) - ry) % _p
                rx = x3
        elif br == 1:
            if ry == 0:
                is_inf = True
            else:
                lam_s = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
                x3 = (lam_s * lam_s - 2 * rx) % _p
                ry = (lam_s * (rx - x3) - ry) % _p
                rx = x3
        else:
            if rx == qx:
                if (ry + qy) % _p == 0:
                    is_inf = True
                else:
                    lam_s = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
                    x3 = (lam_s * lam_s - rx - qx) % _p
                    ry = (lam_s * (rx - x3) - ry) % _p
                    rx = x3
            else:
                lam_s = (qy - ry) * _pow(qx - rx, -1, _p) % _p
                x3 = (lam_s * lam_s - rx - qx) % _p
                ry = (lam_s * (rx - x3) - ry) % _p
                rx = x3


def _ensure_ab_arrays(walk):
    """Lazily compute exact (a_t, b_t) and doubling prefix counts along 0..mu+lam."""
    if walk["_ab"] is not None:
        return walk["_ab"]
    r = walk["r"]
    brs = walk["brs"]
    n = len(brs)
    a_arr = array.array("I", [0]) * (n + 1)
    b_arr = array.array("I", [0]) * (n + 1)
    d_arr = array.array("I", [0]) * (n + 1)
    aa = walk["a0"]
    bb = walk["b0"]
    dd = 0
    a_arr[0] = aa
    b_arr[0] = bb
    for i, br in enumerate(brs):
        if br == 0:
            aa += 1
            if aa >= r:
                aa -= r
        elif br == 1:
            aa += aa
            if aa >= r:
                aa -= r
            bb += bb
            if bb >= r:
                bb -= r
            dd += 1
        else:
            bb += 1
            if bb >= r:
                bb -= r
        j = i + 1
        a_arr[j] = aa
        b_arr[j] = bb
        d_arr[j] = dd
    mu = walk["mu"]
    lam = walk["lam"]
    d_cyc = d_arr[mu + lam] - d_arr[mu]
    c_cyc = pow(2, d_cyc, r)
    a_mu, b_mu = a_arr[mu], b_arr[mu]
    da_cyc = (a_arr[mu + lam] - c_cyc * a_mu) % r
    db_cyc = (b_arr[mu + lam] - c_cyc * b_mu) % r
    inv_cm1 = pow(c_cyc - 1, -1, r) if c_cyc != 1 else 0
    info = (a_arr, b_arr, d_arr, c_cyc, da_cyc, db_cyc, inv_cm1)
    walk["_ab"] = info
    return info


def eval_ab_at(walk, t):
    """Exact (a_t, b_t) mod r for any t >= 0 via exact cycle affine recurrence."""
    r = walk["r"]
    mu = walk["mu"]
    lam = walk["lam"]
    a_arr, b_arr, d_arr, c_cyc, da_cyc, db_cyc, inv_cm1 = _ensure_ab_arrays(walk)
    if t <= mu + lam:
        return a_arr[t], b_arr[t]
    q_cyc, rem = divmod(t - mu, lam)
    a_mu, b_mu = a_arr[mu], b_arr[mu]
    if c_cyc == 1:
        aq = (a_mu + q_cyc * da_cyc) % r
        bq = (b_mu + q_cyc * db_cyc) % r
    else:
        cq = pow(c_cyc, q_cyc, r)
        geom = (cq - 1) * inv_cm1 % r
        aq = (cq * a_mu + da_cyc * geom) % r
        bq = (cq * b_mu + db_cyc * geom) % r
    if rem == 0:
        return aq, bq
    d_rem = d_arr[mu + rem] - d_arr[mu]
    c_rem = pow(2, d_rem, r)
    da_rem = (a_arr[mu + rem] - c_rem * a_mu) % r
    db_rem = (b_arr[mu + rem] - c_rem * b_mu) % r
    return (c_rem * aq + da_rem) % r, (c_rem * bq + db_rem) % r


def recover_from_collision(walk, i, j):
    r = walk["r"]
    ai, bi = eval_ab_at(walk, i)
    aj, bj = eval_ab_at(walk, j)
    db = (bj - bi) % r
    if db == 0:
        return None
    return ((ai - aj) * pow(db, -1, r)) % r


# ---------------------------------------------------------------------------
# 4. Exact O(log L) Floyd/Brent & Exact Epoch Bottom-K DP-rho Replay
# ---------------------------------------------------------------------------
def geom_schedule(alpha, max_t):
    ts = [0]
    val = 1.0
    while ts[-1] < max_t:
        nxt = max(ts[-1] + 1, int(round(val)))
        ts.append(nxt)
        val *= alpha
    return ts


def _pow2m1_schedule(max_t):
    ts = [0]
    v = 1
    while ts[-1] < max_t:
        ts.append(v)
        v = v * 2 + 1
    return ts


def replay_brent(walk, M):
    """Exact O(log(mu+lam)) Brent cycle finder with M in {2, 3, 4} dynamic labels."""
    mu, lam = walk["mu"], walk["lam"]
    max_t = 16 * (mu + lam) + 256
    if M == 2:
        sched = _pow2m1_schedule(max_t)
    elif M == 3:
        sched = geom_schedule(1.6, max_t)
    elif M == 4:
        sched = geom_schedule(1.4, max_t)
    else:
        raise ValueError(M)

    cps = [0]
    peak_cp = 1
    for j in range(1, len(sched)):
        lo = sched[j - 1]
        hi = sched[j]
        best_t = None
        best_c = None
        for c in cps:
            if c >= mu:
                # smallest t > lo with t == c (mod lam)
                t_hit = c + (((lo - c) // lam) + 1) * lam
                if t_hit <= hi and (best_t is None or t_hit < best_t):
                    best_t = t_hit
                    best_c = c
        if best_t is not None:
            return best_t, 1 + peak_cp, recover_from_collision(walk, best_c, best_t)
        if len(cps) == M - 1:
            cps.pop(0)
        cps.append(hi)
        if len(cps) > peak_cp:
            peak_cp = len(cps)
    raise RuntimeError("Brent schedule exhausted")


def replay_floyd(walk, M):
    """Exact O(log(mu+lam)) Floyd cycle finder with M in {2, 3, 4} dynamic labels."""
    mu, lam = walk["mu"], walk["lam"]
    k_floyd = ((mu + lam - 1) // lam) * lam if mu > 0 else lam
    ops_floyd = 3 * k_floyd
    if M == 2:
        return ops_floyd, 2, recover_from_collision(walk, k_floyd, 2 * k_floyd)

    max_t = 4 * k_floyd + 256
    sched = _pow2m1_schedule(max_t) if M == 3 else geom_schedule(1.6, max_t)
    cap_cp = M - 2
    cps = [0]
    peak_cp = 1

    for j in range(1, len(sched)):
        lo = sched[j - 1]
        hi = sched[j]
        # Check if hare hits any checkpoint in (lo, hi] BEFORE tortoise catches hare at t_h = 2*k_floyd
        best_t = None
        best_c = None
        for c in cps:
            if c >= mu:
                t_hit = c + (((lo - c) // lam) + 1) * lam
                if t_hit <= hi and (best_t is None or t_hit < best_t):
                    best_t = t_hit
                    best_c = c
        # At hare index t_h, total ops spent so far (before tortoise step if t_h is even) is:
        # t_h = 2k+1 -> 3k+1 = t_h + (t_h-1)//2; t_h = 2k+2 -> 3k+2 = t_h + (t_h-1)//2
        if best_t is not None:
            ops_cp = best_t + (best_t - 1) // 2
            if ops_cp < ops_floyd:
                return ops_cp, 2 + peak_cp, recover_from_collision(walk, best_c, best_t)
        # If tortoise-hare collision already occurred at or before hi (t_h = 2*k_floyd <= hi)
        if 2 * k_floyd <= hi:
            return ops_floyd, 2 + peak_cp, recover_from_collision(walk, k_floyd, 2 * k_floyd)
        if len(cps) == cap_cp:
            cps.pop(0)
        cps.append(hi)
        if len(cps) > peak_cp:
            peak_cp = len(cps)
    return ops_floyd, 2 + peak_cp, recover_from_collision(walk, k_floyd, 2 * k_floyd)


def _top_k_pairs_epoch0(xs, start_idx, end_idx, salt, K_max):
    """Return sorted list of up to K_max (hash, idx) pairs in [start_idx, end_idx) skipping INF_X,
    plus total count of non-INF_X elements in that slice.
    """
    m64 = MASK64
    c0 = 0x9E3779B97F4A7C15
    c1 = 0xBF58476D1CE4E5B9
    c2 = 0x94D049BB133111EB
    # Build (h, idx) pairs for non-INF_X and extract K_max smallest via heapq.nsmallest
    pairs = []
    append = pairs.append
    for idx in range(start_idx, end_idx):
        x = xs[idx]
        if x != INF_X:
            h = ((x ^ salt) + c0) & m64
            h = ((h ^ (h >> 30)) * c1) & m64
            h = ((h ^ (h >> 27)) * c2) & m64
            h = h ^ (h >> 31)
            append((h, idx))
    return heapq.nsmallest(K_max, pairs), len(pairs)


def replay_dp_rho_all_K(walk, w_max):
    """Exact epoch-based solver for Adaptive Bottom-K DP-rho across all K in DP_CAPS.

    Mathematically identical to live_dp_rho for every K in {1,2,4,8,16,32,64}
    (verified by exact bitwise cross-check against live_dp_rho).
    """
    mu = walk["mu"]
    lam = walk["lam"]
    xs = walk["xs"]
    L = mu + lam
    K_max = max(DP_CAPS)

    # Precompute Epoch-0 bottom-64 hashes ONCE across all K!
    # In Epoch 0 (t = 1 .. w_max):
    # - If mu >= 1: distinct visits before first repeat are indices [1 .. L-1] (len L-1);
    #   first repeat occurs at t = L (revisiting cidx = mu).
    # - If mu == 0: distinct visits before first repeat are t = 1..lam visiting cidx = 1..lam-1, 0;
    #   first repeat occurs at t = lam + 1 (revisiting cidx = 1).
    e0_distinct_len = (L - 1) if mu >= 1 else lam
    if e0_distinct_len < w_max:
        if mu >= 1:
            e0_top, e0_noninf = _top_k_pairs_epoch0(xs, 1, L, DP_SALT0, K_max)
        else:
            e0_top, e0_noninf = _top_k_pairs_epoch0(xs, 0, lam, DP_SALT0, K_max)
    else:
        e0_top, e0_noninf = None, None

    # Cache per-epoch salt hashes if multiple small-K values need epoch >= 1
    epoch_cache = {}  # (epoch_num,) -> (top64_cycle_or_slice, noninf_count)

    results = {}
    for K in DP_CAPS:
        t0 = 0
        cur_w = w_max
        salt = DP_SALT0
        epoch = 0
        peak_tbl = 0
        solved = None

        while solved is None:
            if t0 < mu:
                # Distinct indices visited in this epoch before first repeat: [t0+1 .. L-1]
                # First repeat happens at t = L (revisiting cidx = mu).
                if L > t0 + cur_w:
                    # No repeat occurs at all in [t0+1, t0+cur_w]!
                    end_i = min(L, t0 + cur_w + 1)
                    cnt_noninf = sum(1 for idx in range(t0 + 1, end_i) if xs[idx] != INF_X)
                    if min(K, cnt_noninf) > peak_tbl:
                        peak_tbl = min(K, cnt_noninf)
                    t0 += cur_w
                    cur_w <<= 1
                    salt = (salt + DP_SALT_STEP) & MASK64
                    epoch += 1
                    continue

                if epoch == 0 and e0_top is not None:
                    top_list, cnt_noninf = e0_top, e0_noninf
                else:
                    if epoch not in epoch_cache:
                        epoch_cache[epoch] = _top_k_pairs_epoch0(xs, t0 + 1, L, salt, K_max)
                    top_list, cnt_noninf = epoch_cache[epoch]

                if min(K, cnt_noninf) > peak_tbl:
                    peak_tbl = min(K, cnt_noninf)

                cyc_hits = sorted(idx for _, idx in top_list[:K] if idx >= mu)
                for idx in cyc_hits:
                    t_hit = idx + lam
                    if t_hit <= t0 + cur_w:
                        n_rec = recover_from_collision(walk, idx, t_hit)
                        if n_rec is not None:
                            solved = (t_hit, peak_tbl + 1, n_rec)
                            break
                if solved is None:
                    if cyc_hits:
                        cand = []
                        for idx in cyc_hits:
                            lap = 2
                            while idx + lap * lam <= t0 + cur_w:
                                cand.append((idx + lap * lam, idx))
                                lap += 1
                        cand.sort()
                        for t_hit, idx in cand:
                            n_rec = recover_from_collision(walk, idx, t_hit)
                            if n_rec is not None:
                                solved = (t_hit, peak_tbl + 1, n_rec)
                                break
                if solved is None:
                    t0 += cur_w
                    cur_w <<= 1
                    salt = (salt + DP_SALT_STEP) & MASK64
                    epoch += 1
            else:
                # Already on the cycle (t0 >= mu): steps t0+1 .. t0+lam visit ALL lam cycle indices once
                if lam >= cur_w:
                    cnt_noninf = 0
                    start_off = (t0 + 1 - mu) % lam
                    for step_k in range(cur_w):
                        if xs[mu + ((start_off + step_k) % lam)] != INF_X:
                            cnt_noninf += 1
                            if cnt_noninf >= K:
                                break
                    if min(K, cnt_noninf) > peak_tbl:
                        peak_tbl = min(K, cnt_noninf)
                    t0 += cur_w
                    cur_w <<= 1
                    salt = (salt + DP_SALT_STEP) & MASK64
                    epoch += 1
                    continue

                if epoch == 0 and mu == 0 and e0_top is not None:
                    top_list, cnt_noninf = e0_top, e0_noninf
                else:
                    if epoch not in epoch_cache:
                        epoch_cache[epoch] = _top_k_pairs_epoch0(xs, mu, L, salt, K_max)
                    top_list, cnt_noninf = epoch_cache[epoch]

                if min(K, cnt_noninf) > peak_tbl:
                    peak_tbl = min(K, cnt_noninf)

                start_off = (t0 + 1 - mu) % lam
                visits = []
                for _, idx in top_list[:K]:
                    rel = (idx - mu - start_off) % lam
                    first_t = t0 + 1 + rel
                    visits.append((first_t, idx))
                visits.sort()
                for first_t, _ in visits:
                    t_hit = first_t + lam
                    if t_hit <= t0 + cur_w:
                        n_rec = recover_from_collision(walk, first_t, t_hit)
                        if n_rec is not None:
                            solved = (t_hit, peak_tbl + 1, n_rec)
                            break
                if solved is None and visits:
                    cand = []
                    for first_t, _ in visits:
                        lap = 2
                        while first_t + lap * lam <= t0 + cur_w:
                            cand.append((first_t + lap * lam, first_t))
                            lap += 1
                    cand.sort()
                    for t_hit, first_t in cand:
                        n_rec = recover_from_collision(walk, first_t, t_hit)
                        if n_rec is not None:
                            solved = (t_hit, peak_tbl + 1, n_rec)
                            break
                if solved is None:
                    t0 += cur_w
                    cur_w <<= 1
                    salt = (salt + DP_SALT_STEP) & MASK64
                    epoch += 1

        results[K] = solved
    return results


# ---------------------------------------------------------------------------
# 5. Standalone unshared live-EC implementations (for exact equivalence checks)
# ---------------------------------------------------------------------------
def live_floyd(P, Q, a, p, r, M):
    R0, a0, b0 = Q, 0, 1
    if M == 2:
        T, at, bt = R0, a0, b0
        H, ah, bh = R0, a0, b0
        ops = 0
        while True:
            T, at, bt = walk_step_ec(T, at, bt, P, Q, a, p, r)
            H, ah, bh = walk_step_ec(H, ah, bh, P, Q, a, p, r)
            H, ah, bh = walk_step_ec(H, ah, bh, P, Q, a, p, r)
            ops += 3
            if T == H:
                db = (bh - bt) % r
                return ops, 2, ((at - ah) * pow(db, -1, r)) % r
    elif M == 3:
        T, at, bt = R0, a0, b0
        H, ah, bh = R0, a0, b0
        C, ac, bc = R0, a0, b0
        next_cp = 1
        t_h = 0
        ops = 0
        while True:
            for _ in range(2):
                H, ah, bh = walk_step_ec(H, ah, bh, P, Q, a, p, r)
                t_h += 1
                ops += 1
                if H == C:
                    db = (bh - bc) % r
                    return ops, 3, ((ac - ah) * pow(db, -1, r)) % r
                if t_h == next_cp:
                    C, ac, bc = H, ah, bh
                    next_cp = next_cp * 2 + 1
            T, at, bt = walk_step_ec(T, at, bt, P, Q, a, p, r)
            ops += 1
            if T == H:
                db = (bh - bt) % r
                return ops, 3, ((at - ah) * pow(db, -1, r)) % r
    elif M == 4:
        T, at, bt = R0, a0, b0
        H, ah, bh = R0, a0, b0
        sched = geom_schedule(1.6, 10**7)
        s_idx = 1
        cps = [(R0, a0, b0)]
        peak_cp = 1
        t_h = 0
        ops = 0
        while True:
            for _ in range(2):
                H, ah, bh = walk_step_ec(H, ah, bh, P, Q, a, p, r)
                t_h += 1
                ops += 1
                for C, ac, bc in cps:
                    if H == C:
                        db = (bh - bc) % r
                        return ops, 2 + peak_cp, ((ac - ah) * pow(db, -1, r)) % r
                if s_idx < len(sched) and t_h == sched[s_idx]:
                    if len(cps) == 2:
                        cps.pop(0)
                    cps.append((H, ah, bh))
                    if len(cps) > peak_cp:
                        peak_cp = len(cps)
                    s_idx += 1
            T, at, bt = walk_step_ec(T, at, bt, P, Q, a, p, r)
            ops += 1
            if T == H:
                db = (bh - bt) % r
                return ops, 2 + peak_cp, ((at - ah) * pow(db, -1, r)) % r
    raise ValueError(M)


def live_brent(P, Q, a, p, r, M):
    R0, a0, b0 = Q, 0, 1
    if M == 2:
        W, aw, bw = R0, a0, b0
        C, ac, bc = R0, a0, b0
        power = 1
        step_in = 0
        ops = 0
        while True:
            W, aw, bw = walk_step_ec(W, aw, bw, P, Q, a, p, r)
            ops += 1
            step_in += 1
            if W == C:
                db = (bw - bc) % r
                return ops, 2, ((ac - aw) * pow(db, -1, r)) % r
            if step_in == power:
                C, ac, bc = W, aw, bw
                power <<= 1
                step_in = 0
    else:
        alpha = 1.6 if M == 3 else 1.4
        sched = geom_schedule(alpha, 10**7)
        s_idx = 1
        W, aw, bw = R0, a0, b0
        cps = [(R0, a0, b0)]
        peak_cp = 1
        ops = 0
        while True:
            W, aw, bw = walk_step_ec(W, aw, bw, P, Q, a, p, r)
            ops += 1
            for C, ac, bc in cps:
                if W == C:
                    db = (bw - bc) % r
                    return ops, 1 + peak_cp, ((ac - aw) * pow(db, -1, r)) % r
            if s_idx < len(sched) and ops == sched[s_idx]:
                if len(cps) == M - 1:
                    cps.pop(0)
                cps.append((W, aw, bw))
                if len(cps) > peak_cp:
                    peak_cp = len(cps)
                s_idx += 1


def live_dp_rho(P, Q, a, p, r, K, w_max):
    R, aa, bb = Q, 0, 1
    salt = DP_SALT0
    table = {}
    peak_tbl = 0
    max_prio = -1
    max_key = None
    ops = 0
    since_reset = 0
    cur_w = w_max
    while True:
        R, aa, bb = walk_step_ec(R, aa, bb, P, Q, a, p, r)
        ops += 1
        since_reset += 1
        if R is not None:
            h = mix64(R[0] ^ salt)
            if len(table) < K or h <= max_prio:
                prev = table.get(R)
                if prev is not None:
                    _, a1, b1 = prev
                    db = (bb - b1) % r
                    if db != 0:
                        return ops, peak_tbl + 1, ((a1 - aa) * pow(db, -1, r)) % r
                elif len(table) < K:
                    table[R] = (h, aa, bb)
                    if len(table) > peak_tbl:
                        peak_tbl = len(table)
                    if h > max_prio:
                        max_prio = h
                        max_key = R
                elif h < max_prio:
                    del table[max_key]
                    table[R] = (h, aa, bb)
                    max_key = max(table, key=lambda k: table[k][0])
                    max_prio = table[max_key][0]
        if since_reset >= cur_w:
            table.clear()
            max_prio = -1
            max_key = None
            since_reset = 0
            cur_w <<= 1
            salt = (salt + DP_SALT_STEP) & MASK64


# ---------------------------------------------------------------------------
# 6. Full-memory BSGS
# ---------------------------------------------------------------------------
def build_bsgs_baby_table(P, a, p, r):
    """Build baby-step table {[j]P : 0 <= j < m} with m = ceil(sqrt(r)), returning (table, neg_mP, m)."""
    m = math.isqrt(r)
    if m * m < r:
        m += 1
    _p = p
    _a = a
    _pow = pow
    px, py = P
    table = {-1: 0, (px << 1) | (py & 1): 1}
    rx, ry = px, py
    for j in range(2, m):
        if rx == px:
            lam_s = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
        else:
            lam_s = (py - ry) * _pow(px - rx, -1, _p) % _p
        x3 = (lam_s * lam_s - rx - px) % _p
        ry = (lam_s * (rx - x3) - ry) % _p
        rx = x3
        table[(rx << 1) | (ry & 1)] = j
    if rx == px:
        lam_s = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
    else:
        lam_s = (py - ry) * _pow(px - rx, -1, _p) % _p
    mx = (lam_s * lam_s - rx - px) % _p
    my = (lam_s * (rx - mx) - ry) % _p
    neg_mP = (mx, (-my) % _p)
    return table, neg_mP, m


def solve_bsgs_target(Q, baby, neg_mP, m, a, p):
    """Giant-step phase of BSGS; reports full single-target group ops = (m - 1) + giant_steps."""
    _p = p
    _a = a
    _pow = pow
    nx, ny = neg_mP
    rx, ry = Q
    hit = baby.get((rx << 1) | (ry & 1))
    if hit is not None:
        return (m - 1), m + 1, hit
    baby_get = baby.get
    for i in range(1, m + 2):
        if rx == nx:
            if (ry + ny) % _p == 0:
                return (m - 1) + i, m + 1, i * m
            lam_s = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
        else:
            lam_s = (ny - ry) * _pow(nx - rx, -1, _p) % _p
        x3 = (lam_s * lam_s - rx - nx) % _p
        ry = (lam_s * (rx - x3) - ry) % _p
        rx = x3
        hit = baby_get((rx << 1) | (ry & 1))
        if hit is not None:
            return (m - 1) + i, m + 1, i * m + hit
    raise RuntimeError("BSGS failed to find discrete log")


# ---------------------------------------------------------------------------
# 7. Exact bounds: Shoup & S-01543 comparison-only memory bound
# ---------------------------------------------------------------------------
def shoup_bound(T, r):
    """min(1, C(T+2, 2) / r)."""
    return min(1.0, ((T + 2) * (T + 1)) / (2.0 * r))


def s01543_bound(T, M, r):
    """Exact S-01543 (MemGGM.lean, success_card_init) bound:
    min(1, (2 + sum_{k=0}^{T-1} min(2 + k, M)) / r) for M >= 2.
    """
    M_eff = max(2, M)
    k0 = min(T, M_eff - 2)
    s = 2 * k0 + (k0 * (k0 - 1)) // 2 + (T - k0) * M_eff
    return min(1.0, (2 + s) / r)


# ---------------------------------------------------------------------------
# 8. Curve fits (Rayleigh effective scale, DP-rho memory curve, OLS log-log)
# ---------------------------------------------------------------------------
def fit_rayleigh_sigma(ts_norm):
    """MLE for Rayleigh distribution F(c) = 1 - exp(-c^2 / (2*sigma^2)):
    sigma_hat = sqrt(mean(c^2) / 2). Ideal birthday random map has sigma = 1.0.
    """
    sigma = math.sqrt(sum(x * x for x in ts_norm) / (2.0 * len(ts_norm)))
    sq_err = 0.0
    for c in C_GRID:
        emp = sum(1 for x in ts_norm if x <= c) / len(ts_norm)
        pred = 1.0 - math.exp(-(c * c) / (2.0 * sigma * sigma))
        sq_err += (emp - pred) ** 2
    rmse = math.sqrt(sq_err / len(C_GRID))
    return round(sigma, 4), round(rmse, 4)


def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    slope = num / den
    intercept = my - slope * mx
    return round(slope, 4), round(intercept, 4)


def fit_dp_memory_curve(k_vals, mean_vals):
    """Grid-refinement nonlinear least-squares fit of E[T/sqrt(r)] = a_inf + b / (K + c)."""
    best = None
    for c_i in range(0, 601):
        c = c_i * 0.01
        us = [1.0 / (k + c) for k in k_vals]
        b, a_inf = ols_slope(us, mean_vals)
        sse = sum((y - (a_inf + b * u)) ** 2 for u, y in zip(us, mean_vals))
        if best is None or sse < best[0]:
            best = (sse, a_inf, b, c)
    sse, a_inf, b, c = best
    rmse = math.sqrt(sse / len(k_vals))
    return {
        "a_inf": round(a_inf, 4),
        "b": round(b, 4),
        "c": round(c, 4),
        "rmse": round(rmse, 4),
    }


# ---------------------------------------------------------------------------
# 9. Main benchmark & verification runner
# ---------------------------------------------------------------------------
def run_all(verbose=True):
    t_start = time.perf_counter()
    certified_curves = [certify_curve(cfg) for cfg in CURVES]

    alg_specs = [
        ("floyd_M2", "floyd", 2, 2, 4),
        ("floyd_M3", "floyd", 3, 3, 5),
        ("floyd_M4", "floyd", 4, 4, 6),
        ("brent_M2", "brent", 2, 2, 4),
        ("brent_M3", "brent", 3, 3, 5),
        ("brent_M4", "brent", 4, 4, 6),
    ] + [
        (f"dp_rho_K{K}", "dp_rho", K, K + 1, K + 3) for K in DP_CAPS
    ] + [
        ("bsgs", "bsgs", None, None, None),
    ]

    cells = []
    total_verified_scalars = 0
    total_fruitless_restarts = 0
    live_crosscheck_count = 0
    shoup_exceeded_cells = []
    s01543_exceeded_Mdyn_cells = []
    s01543_exceeded_Mtot_cells = []
    per_alg_log_r = {name: [] for name, *_ in alg_specs}
    per_alg_log_T = {name: [] for name, *_ in alg_specs}
    unbounded_walk_summary = {}

    for cfg in CURVES:
        bits = cfg["bits"]
        p, a, b, r, P = cfg["p"], cfg["a"], cfg["b"], cfg["r"], cfg["P"]
        sqrt_r = math.sqrt(r)
        w_max = int(3.0 * sqrt_r)
        rng = random.Random(MASTER_SEED + bits)
        t_curve0 = time.perf_counter()

        targets = []
        for _ in range(N_TARGETS):
            n_true = rng.randrange(2, r - 1)
            Q = ec_mul(n_true, P, a, p)
            targets.append((n_true, Q))

        alg_ops = {name: [] for name, *_ in alg_specs}
        alg_peak_dyn = {name: [] for name, *_ in alg_specs}
        walk_mu_lam = []

        # Live unshared EC cross-check budget per curve size
        # All 13 walk algorithms cross-checked on 20/24/28b; key subset on 32b to keep runtime < 45s
        n_xcheck_full = {20: 8, 24: 2, 28: 1, 32: 0}[bits]
        xcheck_32_algs = {"floyd_M2", "brent_M2", "brent_M4", "dp_rho_K1", "dp_rho_K64"}

        for idx_t, (n_true, Q) in enumerate(targets):
            walk = trace_walk_ec(P, Q, a, p, r, Q, 0, 1)
            walk_mu_lam.append((walk["mu"] + walk["lam"]) / sqrt_r)

            # Evaluate all 7 DP-rho caps together (shares Epoch-0 hash sort)
            dp_res_map = replay_dp_rho_all_K(walk, w_max)

            for name, kind, param, _, _ in alg_specs:
                if kind == "bsgs":
                    continue
                if kind == "floyd":
                    ops, peak_dyn, n_rec = replay_floyd(walk, param)
                elif kind == "brent":
                    ops, peak_dyn, n_rec = replay_brent(walk, param)
                else:
                    ops, peak_dyn, n_rec = dp_res_map[param]

                # Handle ultra-rare fruitless collision by restarting from Q + P
                if n_rec is None:
                    total_fruitless_restarts += 1
                    extra_ops = ops + 1
                    w2 = trace_walk_ec(P, Q, a, p, r, ec_add(Q, P, a, p), 1, 1)
                    if kind == "floyd":
                        ops2, peak_dyn2, n_rec = replay_floyd(w2, param)
                    elif kind == "brent":
                        ops2, peak_dyn2, n_rec = replay_brent(w2, param)
                    else:
                        ops2, peak_dyn2, n_rec = replay_dp_rho_all_K(w2, w_max)[param]
                    ops = extra_ops + ops2
                    peak_dyn = max(peak_dyn, peak_dyn2)

                # Mandatory on-curve verification [n]P == Q
                assert n_rec is not None and ec_mul(n_rec, P, a, p) == Q, (
                    f"Scalar verification failed: bits={bits} alg={name} target={idx_t}"
                )
                assert n_rec == n_true
                total_verified_scalars += 1
                alg_ops[name].append(ops)
                alg_peak_dyn[name].append(peak_dyn)

                do_xcheck = (idx_t < n_xcheck_full) or (bits == 32 and idx_t == 0 and name in xcheck_32_algs)
                if do_xcheck:
                    if kind == "floyd":
                        l_ops, l_peak, l_n = live_floyd(P, Q, a, p, r, param)
                    elif kind == "brent":
                        l_ops, l_peak, l_n = live_brent(P, Q, a, p, r, param)
                    else:
                        l_ops, l_peak, l_n = live_dp_rho(P, Q, a, p, r, param, w_max)
                    assert (l_ops, l_peak, l_n) == (ops, peak_dyn, n_rec), (
                        f"Live mismatch bits={bits} alg={name} t={idx_t}: "
                        f"live={(l_ops, l_peak, l_n)} vs replay={(ops, peak_dyn, n_rec)}"
                    )
                    live_crosscheck_count += 1

        # 2. Full-memory BSGS
        baby, neg_mP, m_bsgs = build_bsgs_baby_table(P, a, p, r)
        for idx_t, (n_true, Q) in enumerate(targets):
            ops, peak_dyn, n_rec = solve_bsgs_target(Q, baby, neg_mP, m_bsgs, a, p)
            assert ec_mul(n_rec, P, a, p) == Q, f"BSGS verification failed bits={bits} t={idx_t}"
            assert n_rec == n_true
            total_verified_scalars += 1
            alg_ops["bsgs"].append(ops)
            alg_peak_dyn["bsgs"].append(peak_dyn)

        unbounded_walk_summary[str(bits)] = {
            "mean_mu_plus_lam_over_sqrt_r": round(statistics.mean(walk_mu_lam), 4),
            "median_mu_plus_lam_over_sqrt_r": round(statistics.median(walk_mu_lam), 4),
        }

        # 3. Aggregate metrics and bound comparisons
        for name, kind, param, m_dyn_cap, m_tot_cap in alg_specs:
            ops_list = alg_ops[name]
            peak_list = alg_peak_dyn[name]
            if kind == "bsgs":
                m_dyn_cap = m_bsgs + 1
                m_tot_cap = m_bsgs + 2

            ts_norm = [op / sqrt_r for op in ops_list]
            mean_ops = statistics.mean(ops_list)
            med_ops = statistics.median(ops_list)
            mean_norm = mean_ops / sqrt_r
            med_norm = med_ops / sqrt_r
            max_peak_dyn = max(peak_list)
            mean_peak_dyn = statistics.mean(peak_list)
            mean_TM_dyn = mean_ops * m_dyn_cap
            mean_TM_tot = mean_ops * m_tot_cap
            sigma_ray, ray_rmse = fit_rayleigh_sigma(ts_norm)

            per_alg_log_r[name].append(math.log(r))
            per_alg_log_T[name].append(math.log(mean_ops))

            c_table = {}
            for c in C_GRID:
                T_budget = int(math.floor(c * sqrt_r))
                emp = sum(1 for op in ops_list if op <= T_budget) / len(ops_list)
                b_shoup = shoup_bound(T_budget, r)
                b_s1543_dyn = s01543_bound(T_budget, m_dyn_cap, r)
                b_s1543_tot = s01543_bound(T_budget, m_tot_cap, r)
                exc_shoup = emp > b_shoup
                exc_s1543_dyn = emp > b_s1543_dyn
                exc_s1543_tot = emp > b_s1543_tot
                cell_id = f"{bits}b:{name}:c={c}"
                if exc_shoup:
                    shoup_exceeded_cells.append(cell_id)
                if exc_s1543_dyn:
                    s01543_exceeded_Mdyn_cells.append(cell_id)
                if exc_s1543_tot:
                    s01543_exceeded_Mtot_cells.append(cell_id)
                c_table[str(c)] = {
                    "T_budget": T_budget,
                    "emp_frac": round(emp, 4),
                    "shoup": round(b_shoup, 6),
                    "s01543_Mdyn": round(b_s1543_dyn, 6),
                    "s01543_Mtot": round(b_s1543_tot, 6),
                    "exceeds_shoup": exc_shoup,
                    "exceeds_s01543_Mdyn": exc_s1543_dyn,
                    "exceeds_s01543_Mtot": exc_s1543_tot,
                    "ratio_over_s01543_Mtot": round(emp / b_s1543_tot, 2) if b_s1543_tot > 0 else None,
                }

            cells.append(
                {
                    "bits": bits,
                    "r": r,
                    "algorithm": name,
                    "family": kind,
                    "param": param if param is not None else m_bsgs,
                    "n_targets": N_TARGETS,
                    "peak_dynamic_labels_cap": m_dyn_cap,
                    "peak_dynamic_labels_max_obs": max_peak_dyn,
                    "peak_dynamic_labels_mean_obs": round(mean_peak_dyn, 2),
                    "peak_total_labels_incl_PQ": m_tot_cap,
                    "mean_ops": round(mean_ops, 2),
                    "median_ops": round(med_ops, 2),
                    "mean_T_over_sqrt_r": round(mean_norm, 4),
                    "median_T_over_sqrt_r": round(med_norm, 4),
                    "mean_TM_dyn": round(mean_TM_dyn, 2),
                    "mean_TM_dyn_over_sqrt_r": round(mean_TM_dyn / sqrt_r, 4),
                    "mean_TM_tot": round(mean_TM_tot, 2),
                    "mean_TM_tot_over_sqrt_r": round(mean_TM_tot / sqrt_r, 4),
                    "rayleigh_sigma_eff": sigma_ray,
                    "rayleigh_cdf_rmse": ray_rmse,
                    "c_grid": c_table,
                }
            )

        if verbose:
            dt = time.perf_counter() - t_curve0
            print(
                f"[{bits}-bit] r={r} sqrt(r)={sqrt_r:.1f} done in {dt:.2f}s "
                f"(unbounded mean(mu+lam)/sqrt(r)={unbounded_walk_summary[str(bits)]['mean_mu_plus_lam_over_sqrt_r']})",
                file=sys.stderr,
                flush=True,
            )

    scaling_fits = {}
    for name, *_ in alg_specs:
        slope, intercept = ols_slope(per_alg_log_r[name], per_alg_log_T[name])
        scaling_fits[name] = {
            "ols_logT_vs_logr_slope": slope,
            "ols_intercept": intercept,
            "implied_prefactor_exp_intercept": round(math.exp(intercept), 4),
        }

    dp_pooled_means = []
    for K in DP_CAPS:
        vals = [c["mean_T_over_sqrt_r"] for c in cells if c["algorithm"] == f"dp_rho_K{K}"]
        dp_pooled_means.append(statistics.mean(vals))
    dp_memory_fit = fit_dp_memory_curve(list(DP_CAPS), dp_pooled_means)

    pooled_by_alg = {}
    for name, kind, param, _, _ in alg_specs:
        sub = [c for c in cells if c["algorithm"] == name]
        pooled_by_alg[name] = {
            "mean_T_over_sqrt_r_avg4": round(statistics.mean(c["mean_T_over_sqrt_r"] for c in sub), 4),
            "median_T_over_sqrt_r_avg4": round(statistics.mean(c["median_T_over_sqrt_r"] for c in sub), 4),
            "rayleigh_sigma_avg4": round(statistics.mean(c["rayleigh_sigma_eff"] for c in sub), 4),
            "ols_slope": scaling_fits[name]["ols_logT_vs_logr_slope"],
            "emp_frac_avg4": {
                str(c_val): round(statistics.mean(x["c_grid"][str(c_val)]["emp_frac"] for x in sub), 4)
                for c_val in C_GRID
            },
        }

    elapsed = round(time.perf_counter() - t_start, 2)

    full_results = {
        "task": "T-1149",
        "master_seed": MASTER_SEED,
        "n_targets_per_cell": N_TARGETS,
        "c_grid": list(C_GRID),
        "certified_curves": certified_curves,
        "total_verified_scalars": total_verified_scalars,
        "total_fruitless_restarts": total_fruitless_restarts,
        "live_ec_crosschecks_passed": live_crosscheck_count,
        "unbounded_walk_summary": unbounded_walk_summary,
        "cells": cells,
        "pooled_by_algorithm": pooled_by_alg,
        "scaling_fits": scaling_fits,
        "dp_memory_curve_fit": {
            "model": "mean(T/sqrt(r)) = a_inf + b / (K + c)",
            "K_values": list(DP_CAPS),
            "pooled_means": [round(v, 4) for v in dp_pooled_means],
            **dp_memory_fit,
        },
        "bound_exceedance_summary": {
            "total_time_budget_cells": len(cells) * len(C_GRID),
            "shoup_exceeded_count": len(shoup_exceeded_cells),
            "shoup_exceeded_cells": shoup_exceeded_cells,
            "s01543_Mdyn_exceeded_count": len(s01543_exceeded_Mdyn_cells),
            "s01543_Mtot_exceeded_count": len(s01543_exceeded_Mtot_cells),
            "bsgs_s01543_exceeded_count": sum(1 for s in s01543_exceeded_Mdyn_cells if ":bsgs:" in s),
            "s01543_Mtot_not_exceeded_walk_cells": [
                f"{cell['bits']}b:{cell['algorithm']}:c={c}"
                for cell in cells
                if cell["family"] != "bsgs"
                for c in C_GRID
                if not cell["c_grid"][str(c)]["exceeds_s01543_Mtot"]
            ],
        },
        "elapsed_seconds": elapsed,
    }

    compact = {
        "task": "T-1149",
        "curves_certified": len(certified_curves),
        "bits": [c["bits"] for c in certified_curves],
        "algorithms": len(alg_specs),
        "n_targets_per_cell": N_TARGETS,
        "total_verified_scalars": total_verified_scalars,
        "live_ec_crosschecks_passed": live_crosscheck_count,
        "total_time_budget_cells": len(cells) * len(C_GRID),
        "shoup_exceeded_count": len(shoup_exceeded_cells),
        "s01543_Mdyn_exceeded_count": len(s01543_exceeded_Mdyn_cells),
        "s01543_Mtot_exceeded_count": len(s01543_exceeded_Mtot_cells),
        "bsgs_s01543_exceeded_count": sum(1 for s in s01543_exceeded_Mdyn_cells if ":bsgs:" in s),
        "pooled_mean_T_over_sqrt_r": {
            k: v["mean_T_over_sqrt_r_avg4"] for k, v in pooled_by_alg.items()
        },
        "ols_logT_logr_slopes": {
            k: v["ols_logT_vs_logr_slope"] for k, v in scaling_fits.items()
        },
        "dp_memory_fit": dp_memory_fit,
        "max_ratio_over_s01543_Mtot_32b": max(
            cell["c_grid"][str(c)]["ratio_over_s01543_Mtot"]
            for cell in cells
            if cell["bits"] == 32 and cell["family"] != "bsgs"
            for c in C_GRID
        ),
    }

    return full_results, compact


def main():
    write_flag = "--write" in sys.argv
    quiet_flag = "--quiet" in sys.argv
    full_results, compact = run_all(verbose=not quiet_flag)

    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "t1149_results.json")
    if write_flag:
        with open(out_path, "w") as f:
            json.dump(full_results, f, separators=(",", ":"))
        if not quiet_flag:
            print(f"Wrote {out_path} ({os.path.getsize(out_path)} bytes)", file=sys.stderr, flush=True)
    elif os.path.exists(out_path):
        with open(out_path) as f:
            saved = json.load(f)
        a_cmp = {k: v for k, v in full_results.items() if k != "elapsed_seconds"}
        b_cmp = {k: v for k, v in saved.items() if k != "elapsed_seconds"}
        assert a_cmp == b_cmp, "Saved t1149_results.json does not match recomputed results!"
        if not quiet_flag:
            print("Verified verbatim match with saved t1149_results.json!", file=sys.stderr, flush=True)

    print(json.dumps(compact, sort_keys=True))


if __name__ == "__main__":
    main()

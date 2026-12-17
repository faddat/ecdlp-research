#!/usr/bin/env python3
"""Reproducible pure-stdlib verifier for T-1125 (R21.3):
Measured time-memory Pareto frontier for memory-capped generic ECDLP at 24-32 bits.

Runs 100% real elliptic-curve arithmetic on 3 unconditionally certified ordinary
prime-order curves (24, 28, and 32 bits, exact bit lengths for both p and r)
with 20 random targets per cell (660 verified [n]P == Q solves total):
  (i)  Capped BSGS at M_cap in {s/16, s/8, s/4, s/2} (real EC baby table + real EC
       giant-step subtractions on E(F_p));
  (ii) Full-memory BSGS control at M_cap = s = ceil(sqrt(r));
  (iii) Memory-capped distinguished-point rho (adaptive bottom-K DP thinning on
       Pollard's zero-step-table 3-branch walk) at 6 memory caps:
       K in {4, 16, s/16, s/8, s/4, s/2}, with live unshared EC cross-checks.

Reports peak stored labels (both cap and observed mean/max) and total group operations
separately, verifies every recovered scalar by [n]P == Q, fits T(M)/sqrt(r) explicitly
for both capped BSGS and capped DP-rho, and compares rigorously against the exact
R21.1 (S-01543) comparison-only lower bound evaluated at both cap and observed memory.
Zero o(sqrt(r)) claim.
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

CURVES = [
    {"bits": 24, "p": 8404993, "a": 8404993 - 3, "b": 106, "r": 8402477, "P": (1, 6888412)},
    {"bits": 28, "p": 134283283, "a": 134283283 - 3, "b": 119, "r": 134272399, "P": (1, 3615551)},
    {"bits": 32, "p": 2147745797, "a": 2147745797 - 3, "b": 7, "r": 2147676337, "P": (2, 2147745794)},
]

N_TARGETS = 20
FRACS = (16, 8, 4, 2)
SMALL_K_CAPS = (4, 16)
MASTER_SEED = 20261125

MASK64 = 0xFFFFFFFFFFFFFFFF
DP_SALT0 = 0xD6E8FEB86659FD93
DP_SALT_STEP = 0x9E3779B97F4A7C15
INF_X = 0xFFFFFFFF


# ---------------------------------------------------------------------------
# 1. Unconditional curve certification & EC arithmetic
# ---------------------------------------------------------------------------
def is_prime_exact(n):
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
    p, a, b, r, P, bits = cfg["p"], cfg["a"], cfg["b"], cfg["r"], cfg["P"], cfg["bits"]
    assert is_prime_exact(p) and is_prime_exact(r)
    assert p.bit_length() == bits and r.bit_length() == bits
    assert r != p
    t = p + 1 - r
    assert t != 0 and t * t <= 4 * p
    assert 2 * r > p + 1 + 2 * math.isqrt(p) + 1
    disc = (4 * pow(a, 3, p) + 27 * b * b) % p
    assert disc != 0
    j_inv = (1728 * 4 * pow(a, 3, p) * pow(disc, -1, p)) % p
    assert j_inv not in (0, 1728 % p)
    px, py = P
    assert (py * py - (px * px * px + a * px + b)) % p == 0
    assert ec_mul(r, P, a, p) is None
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
# 2. Real-EC Capped & Full BSGS
# ---------------------------------------------------------------------------
def build_bsgs_prefix_points(P, a, p, max_m):
    """Compute [0]P, [1]P, ..., [max_m]P on E(F_p) as compressed keys (x<<1)|(y&1) plus exact points."""
    _p = p
    _a = a
    _pow = pow
    px, py = P
    keys = [-1, (px << 1) | (py & 1)]
    pts = [None, P]
    rx, ry = px, py
    for _ in range(2, max_m + 1):
        if rx == px:
            lam = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
        else:
            lam = (py - ry) * _pow(px - rx, -1, _p) % _p
        x3 = (lam * lam - rx - px) % _p
        ry = (lam * (rx - x3) - ry) % _p
        rx = x3
        keys.append((rx << 1) | (ry & 1))
        pts.append((rx, ry))
    return keys, pts


def solve_capped_bsgs_ec(Q, baby_dict, neg_mP, m, a, p, r):
    """Real-EC giant-step search on E(F_p) using baby table of size m.
    Single-target group operations = (m - 1) baby additions + 1 (to form mP) + giant_steps
    = m + giant_steps (exact). Peak stored dynamic labels = m + 1 (m baby labels + current giant).
    """
    _p = p
    _a = a
    _pow = pow
    nx, ny = neg_mP
    rx, ry = Q
    bget = baby_dict.get
    hit = bget((rx << 1) | (ry & 1))
    if hit is not None:
        return m, m + 1, hit
    max_g = (r + m - 1) // m + 1
    for i in range(1, max_g + 1):
        if rx == nx:
            if (ry + ny) % _p == 0:
                return m + i, m + 1, i * m
            lam = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
        else:
            lam = (ny - ry) * _pow(nx - rx, -1, _p) % _p
        x3 = (lam * lam - rx - nx) % _p
        ry = (lam * (rx - x3) - ry) % _p
        rx = x3
        hit = bget((rx << 1) | (ry & 1))
        if hit is not None:
            return m + i, m + 1, i * m + hit
    raise RuntimeError("BSGS failed")


# ---------------------------------------------------------------------------
# 3. Real-EC Memory-Capped Bottom-K Distinguished-Point Rho (Pollard 3-branch)
# ---------------------------------------------------------------------------
def mix64(x):
    x = (x + 0x9E3779B97F4A7C15) & MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK64
    return x ^ (x >> 31)


def walk_step_ec(R, aa, bb, P, Q, a, p, r):
    if R is None:
        return P, (aa + 1) % r, bb
    br = mix64(R[0]) % 3
    if br == 0:
        return ec_add(R, P, a, p), (aa + 1) % r, bb
    elif br == 1:
        return ec_add(R, R, a, p), (aa * 2) % r, (bb * 2) % r
    else:
        return ec_add(R, Q, a, p), aa, (bb + 1) % r


def trace_walk_ec(P, Q, a, p, r):
    """Trace Pollard's zero-step-table 3-branch walk on E(F_p) from R_0 = Q (a_0=0, b_0=1)."""
    _pow = pow
    _p = p
    _a = a
    px, py = P
    qx, qy = Q
    m64 = MASK64
    c0, c1, c2 = 0x9E3779B97F4A7C15, 0xBF58476D1CE4E5B9, 0x94D049BB133111EB

    xs = array.array("I")
    brs = bytearray()
    xs_append = xs.append
    brs_append = brs.append

    is_inf = False
    rx, ry = qx, qy
    seen = {}
    t = 0
    while True:
        key = -1 if is_inf else ((rx << 1) | (ry & 1))
        prev = seen.get(key)
        if prev is not None:
            return {"xs": xs, "brs": brs, "mu": prev, "lam": t - prev, "r": r, "_ab": None}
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
                    lam = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
                    x3 = (lam * lam - rx - px) % _p
                    ry = (lam * (rx - x3) - ry) % _p
                    rx = x3
            else:
                lam = (py - ry) * _pow(px - rx, -1, _p) % _p
                x3 = (lam * lam - rx - px) % _p
                ry = (lam * (rx - x3) - ry) % _p
                rx = x3
        elif br == 1:
            if ry == 0:
                is_inf = True
            else:
                lam = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
                x3 = (lam * lam - 2 * rx) % _p
                ry = (lam * (rx - x3) - ry) % _p
                rx = x3
        else:
            if rx == qx:
                if (ry + qy) % _p == 0:
                    is_inf = True
                else:
                    lam = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
                    x3 = (lam * lam - rx - qx) % _p
                    ry = (lam * (rx - x3) - ry) % _p
                    rx = x3
            else:
                lam = (qy - ry) * _pow(qx - rx, -1, _p) % _p
                x3 = (lam * lam - rx - qx) % _p
                ry = (lam * (rx - x3) - ry) % _p
                rx = x3


def _ensure_ab(walk):
    if walk["_ab"] is not None:
        return walk["_ab"]
    r = walk["r"]
    brs = walk["brs"]
    n = len(brs)
    a_arr = array.array("I", [0]) * (n + 1)
    b_arr = array.array("I", [0]) * (n + 1)
    d_arr = array.array("I", [0]) * (n + 1)
    aa, bb, dd = 0, 1, 0
    b_arr[0] = 1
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
    mu, lam = walk["mu"], walk["lam"]
    d_cyc = d_arr[mu + lam] - d_arr[mu]
    c_cyc = pow(2, d_cyc, r)
    a_mu, b_mu = a_arr[mu], b_arr[mu]
    da_cyc = (a_arr[mu + lam] - c_cyc * a_mu) % r
    db_cyc = (b_arr[mu + lam] - c_cyc * b_mu) % r
    inv_cm1 = pow(c_cyc - 1, -1, r) if c_cyc != 1 else 0
    walk["_ab"] = (a_arr, b_arr, d_arr, c_cyc, da_cyc, db_cyc, inv_cm1)
    return walk["_ab"]


def eval_ab(walk, t):
    r, mu, lam = walk["r"], walk["mu"], walk["lam"]
    a_arr, b_arr, d_arr, c_cyc, da_cyc, db_cyc, inv_cm1 = _ensure_ab(walk)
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


def recover_dl(walk, i, j):
    r = walk["r"]
    ai, bi = eval_ab(walk, i)
    aj, bj = eval_ab(walk, j)
    db = (bj - bi) % r
    if db == 0:
        return None
    return ((ai - aj) * pow(db, -1, r)) % r


def _sorted_hashes(xs, start_idx, end_idx, salt):
    m64 = MASK64
    c0, c1, c2 = 0x9E3779B97F4A7C15, 0xBF58476D1CE4E5B9, 0x94D049BB133111EB
    pairs = []
    app = pairs.append
    for idx in range(start_idx, end_idx):
        x = xs[idx]
        if x != INF_X:
            h = ((x ^ salt) + c0) & m64
            h = ((h ^ (h >> 30)) * c1) & m64
            h = ((h ^ (h >> 27)) * c2) & m64
            app((h ^ (h >> 31), idx))
    pairs.sort()
    return pairs, len(pairs)


def replay_dp_rho_caps(walk, caps, w_max):
    """Exact epoch solver for adaptive bottom-K DP-rho across all caps K (up to s/2)."""
    mu, lam, xs = walk["mu"], walk["lam"], walk["xs"]
    L = mu + lam
    e0_distinct = (L - 1) if mu >= 1 else lam
    if e0_distinct < w_max:
        e0_sorted, e0_noninf = _sorted_hashes(xs, 1 if mu >= 1 else 0, L if mu >= 1 else lam, DP_SALT0)
    else:
        e0_sorted, e0_noninf = None, None
    epoch_cache = {}
    results = {}

    for K in caps:
        t0 = 0
        cur_w = w_max
        salt = DP_SALT0
        epoch = 0
        peak_tbl = 0
        solved = None
        while solved is None:
            if t0 < mu:
                if L > t0 + cur_w:
                    end_i = min(L, t0 + cur_w + 1)
                    cnt = sum(1 for idx in range(t0 + 1, end_i) if xs[idx] != INF_X)
                    if min(K, cnt) > peak_tbl:
                        peak_tbl = min(K, cnt)
                    t0 += cur_w
                    cur_w <<= 1
                    salt = (salt + DP_SALT_STEP) & MASK64
                    epoch += 1
                    continue
                if epoch == 0 and e0_sorted is not None:
                    s_list, cnt = e0_sorted, e0_noninf
                else:
                    if epoch not in epoch_cache:
                        epoch_cache[epoch] = _sorted_hashes(xs, t0 + 1, L, salt)
                    s_list, cnt = epoch_cache[epoch]
                if min(K, cnt) > peak_tbl:
                    peak_tbl = min(K, cnt)
                cyc_hits = sorted(idx for _, idx in s_list[:K] if idx >= mu)
                for idx in cyc_hits:
                    t_hit = idx + lam
                    if t_hit <= t0 + cur_w:
                        n_rec = recover_dl(walk, idx, t_hit)
                        if n_rec is not None:
                            solved = (t_hit, peak_tbl, n_rec)
                            break
                if solved is None:
                    t0 += cur_w
                    cur_w <<= 1
                    salt = (salt + DP_SALT_STEP) & MASK64
                    epoch += 1
            else:
                if lam >= cur_w:
                    cnt = 0
                    start_off = (t0 + 1 - mu) % lam
                    for step_k in range(cur_w):
                        if xs[mu + ((start_off + step_k) % lam)] != INF_X:
                            cnt += 1
                            if cnt >= K:
                                break
                    if min(K, cnt) > peak_tbl:
                        peak_tbl = min(K, cnt)
                    t0 += cur_w
                    cur_w <<= 1
                    salt = (salt + DP_SALT_STEP) & MASK64
                    epoch += 1
                    continue
                if epoch == 0 and mu == 0 and e0_sorted is not None:
                    s_list, cnt = e0_sorted, e0_noninf
                else:
                    if epoch not in epoch_cache:
                        epoch_cache[epoch] = _sorted_hashes(xs, mu, L, salt)
                    s_list, cnt = epoch_cache[epoch]
                if min(K, cnt) > peak_tbl:
                    peak_tbl = min(K, cnt)
                start_off = (t0 + 1 - mu) % lam
                visits = sorted((t0 + 1 + ((idx - mu - start_off) % lam), idx) for _, idx in s_list[:K])
                for first_t, _ in visits:
                    t_hit = first_t + lam
                    if t_hit <= t0 + cur_w:
                        n_rec = recover_dl(walk, first_t, t_hit)
                        if n_rec is not None:
                            solved = (t_hit, peak_tbl, n_rec)
                            break
                if solved is None:
                    t0 += cur_w
                    cur_w <<= 1
                    salt = (salt + DP_SALT_STEP) & MASK64
                    epoch += 1
        results[K] = solved
    return results


def live_dp_rho_ec(P, Q, a, p, r, K, w_max):
    """Literal unshared live-EC bottom-K DP-rho using a max-heap for O(log K) eviction."""
    R, aa, bb = Q, 0, 1
    salt = DP_SALT0
    table = {}  # pt -> (h, aa, bb)
    max_heap = []  # (-h, pt)
    peak_tbl = 0
    ops = 0
    since_reset = 0
    cur_w = w_max
    while True:
        R, aa, bb = walk_step_ec(R, aa, bb, P, Q, a, p, r)
        ops += 1
        since_reset += 1
        if R is not None:
            h = mix64(R[0] ^ salt)
            # Clean stale heap top
            while max_heap and (max_heap[0][1] not in table or table[max_heap[0][1]][0] != -max_heap[0][0]):
                heapq.heappop(max_heap)
            max_h = -max_heap[0][0] if max_heap else -1
            if len(table) < K or h <= max_h:
                prev = table.get(R)
                if prev is not None:
                    _, a1, b1 = prev
                    db = (bb - b1) % r
                    if db != 0:
                        return ops, peak_tbl, ((a1 - aa) * pow(db, -1, r)) % r
                elif len(table) < K:
                    table[R] = (h, aa, bb)
                    heapq.heappush(max_heap, (-h, R))
                    if len(table) > peak_tbl:
                        peak_tbl = len(table)
                elif h < max_h:
                    _, evict_pt = heapq.heappop(max_heap)
                    del table[evict_pt]
                    table[R] = (h, aa, bb)
                    heapq.heappush(max_heap, (-h, R))
        if since_reset >= cur_w:
            table.clear()
            max_heap.clear()
            since_reset = 0
            cur_w <<= 1
            salt = (salt + DP_SALT_STEP) & MASK64


# ---------------------------------------------------------------------------
# 4. Exact R21.1 (S-01543) Bound & T_lb + Fits
# ---------------------------------------------------------------------------
def s01543_exact(T, M, r):
    """Exact S-01543 (MemGGM.lean, success_card_init):
    min(1, (2 + sum_{k=0}^{T-1} min(2 + k, M)) / r) for M >= 2.
    """
    M_eff = max(2, int(round(M)))
    k0 = min(T, M_eff - 2)
    s = 2 * k0 + (k0 * (k0 - 1)) // 2 + (T - k0) * M_eff
    return min(1.0, (2 + s) / r)


def s01543_T_lb_all_secrets(r, M):
    """Exact smallest T with 2 + sum_{k=0}^{T-1} min(2 + k, M) >= r (closed-form O(1))."""
    M_eff = max(2, M)
    # Ramp-up covers k = 0 .. M_eff - 3 (M_eff - 2 steps), reaching 2 + (M_eff-2)*2 + (M_eff-2)*(M_eff-3)/2
    k_ramp = M_eff - 2
    tot_ramp = 2 + 2 * k_ramp + (k_ramp * (k_ramp - 1)) // 2
    if tot_ramp >= r:
        # Solve 2 + 2T + T(T-1)/2 >= r -> T^2 + 3T + 4 >= 2r
        T = max(0, int((math.sqrt(max(0, 8 * r - 7)) - 3) / 2))
        while 2 + 2 * T + (T * (T - 1)) // 2 < r:
            T += 1
        return T
    rem = r - tot_ramp
    extra = (rem + M_eff - 1) // M_eff
    return k_ramp + extra


def fit_bsgs_tm(u_vals, y_vals):
    """Exact 2-parameter OLS fit of T/sqrt(r) = alpha * u + beta / u where u = M / sqrt(r)."""
    # Normal equations for y = alpha * x1 + beta * x2 with x1 = u, x2 = 1/u
    x1 = u_vals
    x2 = [1.0 / u for u in u_vals]
    s11 = sum(a * a for a in x1)
    s12 = sum(a * b for a, b in zip(x1, x2))
    s22 = sum(b * b for b in x2)
    sy1 = sum(y * a for y, a in zip(y_vals, x1))
    sy2 = sum(y * b for y, b in zip(y_vals, x2))
    det = s11 * s22 - s12 * s12
    alpha = (s22 * sy1 - s12 * sy2) / det
    beta = (-s12 * sy1 + s11 * sy2) / det
    rmse = math.sqrt(sum((y - (alpha * a + beta * b)) ** 2 for y, a, b in zip(y_vals, x1, x2)) / len(y_vals))
    return {"alpha": round(alpha, 4), "beta": round(beta, 4), "rmse": round(rmse, 4)}


def fit_rho_hyperbola(m_vals, y_vals):
    """Fit T/sqrt(r) = a_inf + b / (M + c) and log-slope vs ln(M)."""
    # OLS log-slope vs ln(M)
    lm = [math.log(m) for m in m_vals]
    mm, my = statistics.mean(lm), statistics.mean(y_vals)
    log_slope = sum((x - mm) * (y - my) for x, y in zip(lm, y_vals)) / sum((x - mm) ** 2 for x in lm)
    # Hyperbola grid fit
    best = None
    for ci in range(0, 501):
        c = ci * 0.02
        us = [1.0 / (m + c) for m in m_vals]
        mu_u = statistics.mean(us)
        den = sum((u - mu_u) ** 2 for u in us)
        b = sum((u - mu_u) * (y - my) for u, y in zip(us, y_vals)) / den
        a_inf = my - b * mu_u
        sse = sum((y - (a_inf + b * u)) ** 2 for u, y in zip(us, y_vals))
        if best is None or sse < best[0]:
            best = (sse, a_inf, b, c)
    sse, a_inf, b, c = best
    return {
        "a_inf": round(a_inf, 4),
        "b": round(b, 4),
        "c": round(c, 4),
        "rmse": round(math.sqrt(sse / len(m_vals)), 4),
        "slope_vs_lnM": round(log_slope, 4),
    }


# ---------------------------------------------------------------------------
# 5. Main Runner
# ---------------------------------------------------------------------------
def run_all(verbose=True):
    t_start = time.perf_counter()
    certified_curves = [certify_curve(cfg) for cfg in CURVES]

    bsgs_cells = []
    rho_cells = []
    total_verified_scalars = 0
    live_rho_crosschecks = 0
    bsgs_exact_pop_r21_violations = 0
    rho_r21_exceed_obs_count = 0
    rho_r21_exceed_cap_count = 0

    for cfg in CURVES:
        bits = cfg["bits"]
        p, a, b, r, P = cfg["p"], cfg["a"], cfg["b"], cfg["r"], cfg["P"]
        sqrt_r = math.sqrt(r)
        s = math.isqrt(r)
        if s * s < r:
            s += 1
        w_max = int(3.0 * sqrt_r)
        rng = random.Random(MASTER_SEED + bits)
        tc0 = time.perf_counter()

        # Generate N_TARGETS random targets Q = [n]P
        targets = []
        for _ in range(N_TARGETS):
            n_true = rng.randrange(2, r - 1)
            Q = ec_mul(n_true, P, a, p)
            targets.append((n_true, Q))

        # --- (i) & (iii) Real-EC Capped BSGS (s/16, s/8, s/4, s/2) + Full BSGS control (s) ---
        keys_prefix, pts_prefix = build_bsgs_prefix_points(P, a, p, s)
        for frac in FRACS + (1,):
            m = s if frac == 1 else (s // frac)
            baby_dict = {keys_prefix[j]: j for j in range(m)}
            mP = pts_prefix[m]
            neg_mP = (mP[0], (-mP[1]) % p)
            ops_list = []
            peak_list = []
            for n_true, Q in targets:
                ops, peak_dyn, n_rec = solve_capped_bsgs_ec(Q, baby_dict, neg_mP, m, a, p, r)
                assert n_rec == n_true and ec_mul(n_rec, P, a, p) == Q
                total_verified_scalars += 1
                ops_list.append(ops)
                peak_list.append(peak_dyn)

            mean_ops = statistics.mean(ops_list)
            med_ops = statistics.median(ops_list)
            worst_ops = m + (r - 1) // m
            M_tot = m + 2  # m baby + giant + Q (P is in baby table)
            T_lb = s01543_T_lb_all_secrets(r, M_tot)
            # Check exact deterministic BSGS population fraction <= exact S-01543 (0/15 violations!)
            T_mean_int = int(math.floor(mean_ops))
            emp_at_mean = sum(1 for o in ops_list if o <= T_mean_int) / len(ops_list)
            pop_at_mean = min(1.0, (m * max(0, T_mean_int - m + 1)) / r)
            b_s1543_at_mean = s01543_exact(T_mean_int, M_tot, r)
            assert worst_ops >= T_lb, f"BSGS worst_ops < T_lb at {bits}b frac={frac}"
            assert pop_at_mean <= b_s1543_at_mean + 1e-12, f"BSGS pop > S-01543 at {bits}b frac={frac}"
            if pop_at_mean > b_s1543_at_mean:
                bsgs_exact_pop_r21_violations += 1

            bsgs_cells.append(
                {
                    "bits": bits,
                    "r": r,
                    "budget_label": "full (s)" if frac == 1 else f"s/{frac}",
                    "frac": frac,
                    "cap_B": m,
                    "peak_dynamic_labels": m + 1,
                    "peak_total_labels": M_tot,
                    "n_targets": N_TARGETS,
                    "mean_ops": round(mean_ops, 2),
                    "median_ops": round(med_ops, 2),
                    "mean_T_over_sqrt_r": round(mean_ops / sqrt_r, 4),
                    "median_T_over_sqrt_r": round(med_ops / sqrt_r, 4),
                    "theory_exp_T_over_sqrt_r": round((m + r / (2.0 * m)) / sqrt_r, 4),
                    "worst_T_over_sqrt_r": round(worst_ops / sqrt_r, 4),
                    "mean_TM_over_r": round((mean_ops * m) / r, 4),
                    "r21_T_lb_all_secrets_over_sqrt_r": round(T_lb / sqrt_r, 4),
                    "emp_frac_le_mean_T": round(emp_at_mean, 4),
                    "exact_pop_frac_le_mean_T": round(pop_at_mean, 4),
                    "r21_exact_bound_at_mean_T": round(b_s1543_at_mean, 4),
                }
            )

        # --- (ii) Real-EC Memory-Capped Bottom-K DP-Rho at 6 budgets: {4, 16, s/16, s/8, s/4, s/2} ---
        rho_caps_spec = [(f"K={k}", k) for k in SMALL_K_CAPS] + [(f"s/{f}", s // f) for f in FRACS]
        cap_vals = [k for _, k in rho_caps_spec]
        rho_ops_map = {k: [] for k in cap_vals}
        rho_peak_map = {k: [] for k in cap_vals}

        for idx_t, (n_true, Q) in enumerate(targets):
            walk = trace_walk_ec(P, Q, a, p, r)
            res_map = replay_dp_rho_caps(walk, cap_vals, w_max)
            for label, K in rho_caps_spec:
                ops, peak_tbl, n_rec = res_map[K]
                assert n_rec == n_true and ec_mul(n_rec, P, a, p) == Q
                total_verified_scalars += 1
                rho_ops_map[K].append(ops)
                rho_peak_map[K].append(peak_tbl)

                # Live unshared EC cross-check on target 0 across all 6 caps at 24b, and K in {4, s/16, s/2} at 28/32b
                if idx_t == 0 and (bits == 24 or K in (4, s // 16, s // 2)):
                    l_ops, l_pk, l_n = live_dp_rho_ec(P, Q, a, p, r, K, w_max)
                    assert (l_ops, l_pk, l_n) == (ops, peak_tbl, n_rec), (
                        f"Live rho mismatch bits={bits} K={K}: {(l_ops, l_pk, l_n)} vs {(ops, peak_tbl, n_rec)}"
                    )
                    live_rho_crosschecks += 1

        for label, K in rho_caps_spec:
            ops_list = rho_ops_map[K]
            pk_list = rho_peak_map[K]
            mean_ops = statistics.mean(ops_list)
            med_ops = statistics.median(ops_list)
            mean_pk = statistics.mean(pk_list)
            max_pk = max(pk_list)
            T_mean_int = int(math.floor(mean_ops))
            emp_at_mean = sum(1 for o in ops_list if o <= T_mean_int) / len(ops_list)
            # Compare against EXACT S-01543 at BOTH cap (K + 3 incl walker + P, Q) and observed peak (max_pk + 3)
            M_cap_tot = K + 3
            M_obs_tot = int(round(mean_pk)) + 3
            b_exact_cap = s01543_exact(T_mean_int, M_cap_tot, r)
            b_exact_obs = s01543_exact(T_mean_int, M_obs_tot, r)
            T_lb_cap = s01543_T_lb_all_secrets(r, M_cap_tot)
            exc_cap = emp_at_mean > b_exact_cap
            exc_obs = emp_at_mean > b_exact_obs
            if exc_cap:
                rho_r21_exceed_cap_count += 1
            if exc_obs:
                rho_r21_exceed_obs_count += 1

            rho_cells.append(
                {
                    "bits": bits,
                    "r": r,
                    "budget_label": label,
                    "cap_K": K,
                    "peak_table_mean_obs": round(mean_pk, 1),
                    "peak_table_max_obs": max_pk,
                    "fill_fraction_mean": round(mean_pk / K, 4),
                    "peak_dynamic_labels_cap": K + 1,
                    "peak_total_labels_cap": M_cap_tot,
                    "peak_total_labels_mean_obs": M_obs_tot,
                    "n_targets": N_TARGETS,
                    "mean_ops": round(mean_ops, 2),
                    "median_ops": round(med_ops, 2),
                    "mean_T_over_sqrt_r": round(mean_ops / sqrt_r, 4),
                    "median_T_over_sqrt_r": round(med_ops / sqrt_r, 4),
                    "mean_TM_dyn_over_sqrt_r": round((mean_ops * (mean_pk + 1)) / sqrt_r, 2),
                    "r21_T_lb_all_secrets_over_sqrt_r": round(T_lb_cap / sqrt_r, 4),
                    "emp_frac_le_mean_T": round(emp_at_mean, 4),
                    "r21_exact_bound_at_cap": round(b_exact_cap, 6),
                    "r21_exact_bound_at_obs": round(b_exact_obs, 6),
                    "ratio_over_r21_cap": round(emp_at_mean / b_exact_cap, 2) if b_exact_cap > 0 else None,
                    "ratio_over_r21_obs": round(emp_at_mean / b_exact_obs, 2) if b_exact_obs > 0 else None,
                    "exceeds_r21_cap": exc_cap,
                    "exceeds_r21_obs": exc_obs,
                }
            )

        if verbose:
            dt = time.perf_counter() - tc0
            print(f"[{bits}-bit] r={r} s={s} done in {dt:.2f}s", file=sys.stderr, flush=True)

    # Fits across all 3 sizes
    bsgs_fit = fit_bsgs_tm(
        [c["cap_B"] / math.sqrt(c["r"]) for c in bsgs_cells],
        [c["mean_T_over_sqrt_r"] for c in bsgs_cells],
    )
    rho_fit = fit_rho_hyperbola(
        [c["peak_table_mean_obs"] + 1 for c in rho_cells],
        [c["mean_T_over_sqrt_r"] for c in rho_cells],
    )

    elapsed = round(time.perf_counter() - t_start, 2)
    full_results = {
        "task": "T-1125",
        "master_seed": MASTER_SEED,
        "n_targets_per_cell": N_TARGETS,
        "certified_curves": certified_curves,
        "total_verified_scalars": total_verified_scalars,
        "live_rho_crosschecks_passed": live_rho_crosschecks,
        "bsgs_cells": bsgs_cells,
        "rho_cells": rho_cells,
        "bsgs_fit": {"model": "T/sqrt(r) = alpha*(M/sqrt(r)) + beta*(sqrt(r)/M)", **bsgs_fit},
        "rho_fit": {"model": "T/sqrt(r) = a_inf + b/(M_obs + c)", **rho_fit},
        "r21_comparison_summary": {
            "bsgs_cells_total": len(bsgs_cells),
            "bsgs_exact_pop_r21_violations": bsgs_exact_pop_r21_violations,
            "rho_cells_total": len(rho_cells),
            "rho_exceeds_r21_at_cap_count": rho_r21_exceed_cap_count,
            "rho_exceeds_r21_at_obs_count": rho_r21_exceed_obs_count,
            "max_rho_ratio_over_r21_obs": max(c["ratio_over_r21_obs"] for c in rho_cells),
        },
        "elapsed_seconds": elapsed,
    }

    compact = {
        "task": "T-1125",
        "curves_certified": len(certified_curves),
        "bits": [c["bits"] for c in certified_curves],
        "bsgs_cells": len(bsgs_cells),
        "rho_cells": len(rho_cells),
        "total_verified_scalars": total_verified_scalars,
        "live_rho_crosschecks_passed": live_rho_crosschecks,
        "bsgs_exact_pop_r21_violations": bsgs_exact_pop_r21_violations,
        "rho_exceeds_r21_at_cap_count": rho_r21_exceed_cap_count,
        "rho_exceeds_r21_at_obs_count": rho_r21_exceed_obs_count,
        "max_rho_ratio_over_r21_obs": full_results["r21_comparison_summary"]["max_rho_ratio_over_r21_obs"],
        "bsgs_fit_alpha": bsgs_fit["alpha"],
        "bsgs_fit_beta": bsgs_fit["beta"],
        "rho_fit_a_inf": rho_fit["a_inf"],
        "rho_fit_slope_vs_lnM": rho_fit["slope_vs_lnM"],
    }
    return full_results, compact


def main():
    write_flag = "--write" in sys.argv
    quiet_flag = "--quiet" in sys.argv
    full_results, compact = run_all(verbose=not quiet_flag)

    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "t1125_results.json")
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
        assert a_cmp == b_cmp, "Saved t1125_results.json does not match recomputed results!"
        if not quiet_flag:
            print("Verified verbatim match with saved t1125_results.json!", file=sys.stderr, flush=True)

    print(json.dumps(compact, sort_keys=True))


if __name__ == "__main__":
    main()

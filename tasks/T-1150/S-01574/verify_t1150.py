#!/usr/bin/env python3
"""Reproducible pure-stdlib verifier for T-1150 (R22 / D-05):
Memory in bits: truncated-label distinguished-point rho and the bit-memory frontier.

Covers:
  1. Unconditional certification of 3 ordinary prime-order elliptic curves at
     24, 28, and 32 bits (consistent with T-1149 / R22).
  2. Truncated-label multi-trail van Oorschot-Wiener distinguished-point rho
     (Pollard zero-step-table 3-branch walk) with 60 verified solves per cell
     across 8 truncation widths h in {8, 9, 10, 12, 16, 20, 24, 32} + full-label
     baseline:
     - Primary dense-DP sweep (d in {4, 6, 8}, ~300 DPs) measuring false-collision
       rate, extra confirm-by-rewalk operations, total bits stored (both
       confirm-by-rewalk and store-(a,b) modes), and exponential bits-vs-time fit.
     - Coarse-DP bit-memory frontier sweep (d_coarse = d + 3 in {7, 9, 11}, ~40 DPs)
       identifying the smallest total bit memory keeping T/sqrt(r) <= 1.5x full-label
       table, compared against log2(C(T,2)/r) and log2(r).
     - Every recovered scalar verified directly on the curve via [n]P == Q, plus
       exact live unshared re-walk cross-checks across all 3 curve sizes and all h.
  3. Exact small-r bit-state optimum for r in {5, 7, 11, 13}, b in {1, 2, 3, 4, 5},
     and T in {1..6} across 3 generic query widths (single-eq w=1, two-slot w=2,
     Shoup-width w_t=t+1) computed by TWO independent exhaustive DP implementations
     (forward reachable-partition DP & backward Bellman value-iteration DP),
     verified by an explicit constructive finite-state machine simulator on all r secrets
     and brute-force merge verification on small cells.
  Zero o(sqrt(r)) claim.
"""

from functools import lru_cache
import json
import math
import os
import random
import statistics
import sys
import time

CURVES = [
    {
        "bits": 24,
        "p": 8404993,
        "a": 8404993 - 3,
        "b": 106,
        "r": 8402477,
        "P": (1, 6888412),
        "d_dense": 4,   # 1/theta = 16 -> ~300 DPs
        "d_coarse": 7,  # 1/theta = 128 -> ~40 DPs
    },
    {
        "bits": 28,
        "p": 134283283,
        "a": 134283283 - 3,
        "b": 119,
        "r": 134272399,
        "P": (1, 3615551),
        "d_dense": 6,   # 1/theta = 64 -> ~300 DPs
        "d_coarse": 9,  # 1/theta = 512 -> ~40 DPs
    },
    {
        "bits": 32,
        "p": 2147745797,
        "a": 2147745797 - 3,
        "b": 7,
        "r": 2147676337,
        "P": (2, 2147745794),
        "d_dense": 8,   # 1/theta = 256 -> ~300 DPs
        "d_coarse": 11, # 1/theta = 2048 -> ~40 DPs
    },
]

N_TARGETS = 60
H_WIDTHS = (8, 9, 10, 12, 16, 20, 24, 32)
MASTER_SEED = 20261150

MASK64 = 0xFFFFFFFFFFFFFFFF
C0 = 0x9E3779B97F4A7C15
C1 = 0xBF58476D1CE4E5B9
C2 = 0x94D049BB133111EB
DP_SALT = 0xD6E8FEB86659FD93


# ---------------------------------------------------------------------------
# 1. Curve certification & EC arithmetic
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


def ec_mul_cost(k):
    """Exact group operation count for binary double-and-add scalar multiplication by k >= 1."""
    if k <= 1:
        return 0
    # Wait: in ec_mul(k, Pt), bit_length(k) doublings (last one unused -> bit_length - 1)
    # plus (popcount(k) - 1) additions when skipping initial R=None add.
    return (k.bit_length() - 1) + (bin(k).count("1") - 1)


def certify_curve(cfg):
    p, a, b, r, P, bits = cfg["p"], cfg["a"], cfg["b"], cfg["r"], cfg["P"], cfg["bits"]
    assert is_prime_exact(p) and is_prime_exact(r)
    assert r.bit_length() == bits and r != p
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
        "j_invariant": j_inv,
        "P": list(P),
        "d_dense": cfg["d_dense"],
        "d_coarse": cfg["d_coarse"],
    }


# ---------------------------------------------------------------------------
# 2. Multi-trail van Oorschot-Wiener DP-rho + Exact Truncated-Label Evaluator
# ---------------------------------------------------------------------------
def walk_one_trail_ec(start_pt, sa, sb, P, Q, a, p, r, d):
    """Walk one trail on E(F_p) from start_pt until hitting a DP (low d bits of dp_hash == 0)
    or reaching max_len = 20 * 2^d. Hashes compressed point key (rx << 1) | (ry & 1) so
    (x, +y) and (x, -y) have distinct DP tags.
    Returns (hit_dp, tlen, end_pt, tag_hi, aa, bb).
    """
    mask = (1 << d) - 1
    max_len = 20 * (1 << d)
    _pow = pow
    _p = p
    _a = a
    _r = r
    px, py = P
    qx, qy = Q
    m64 = MASK64
    c0, c1, c2, salt = C0, C1, C2, DP_SALT

    is_inf = start_pt is None
    rx, ry = (0, 0) if is_inf else start_pt
    aa, bb = sa, sb
    tlen = 0
    while tlen < max_len:
        tlen += 1
        if is_inf:
            is_inf = False
            rx, ry = px, py
            aa += 1
            if aa >= _r:
                aa -= _r
        else:
            h = (rx + c0) & m64
            h = ((h ^ (h >> 30)) * c1) & m64
            h = ((h ^ (h >> 27)) * c2) & m64
            br = (h ^ (h >> 31)) % 3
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
                aa += 1
                if aa >= _r:
                    aa -= _r
            elif br == 1:
                if ry == 0:
                    is_inf = True
                else:
                    lam = (3 * rx * rx + _a) * _pow(2 * ry, -1, _p) % _p
                    x3 = (lam * lam - 2 * rx) % _p
                    ry = (lam * (rx - x3) - ry) % _p
                    rx = x3
                aa += aa
                if aa >= _r:
                    aa -= _r
                bb += bb
                if bb >= _r:
                    bb -= _r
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
                bb += 1
                if bb >= _r:
                    bb -= _r
        if not is_inf:
            pkey = (rx << 1) | (ry & 1)
            dh = ((pkey ^ salt) + c0) & m64
            dh = ((dh ^ (dh >> 30)) * c1) & m64
            dh = ((dh ^ (dh >> 27)) * c2) & m64
            dh ^= dh >> 31
            if (dh & mask) == 0:
                return True, tlen, (rx, ry), dh >> d, aa, bb
    return False, tlen, None, 0, aa, bb


def collect_trails_until_collision(P, Q, a, p, r, d, a_init, b_init, R_init, u_st, v_st, S_step):
    """Run deterministic trail sequence R_0(tid) = R_init + (tid+1)*S_step until the first
    genuine full-label DP collision with b_1 != b_2 (mod r).
    """
    trails = []  # (tid, tlen, pt, tag_hi, aa, bb)
    full_table = {}  # pt -> (tid, aa, bb)
    cur_start = R_init
    sa, sb = a_init, b_init
    tid = 0
    walk_ops = 0
    aborted = 0
    while True:
        cur_start = ec_add(cur_start, S_step, a, p)
        sa = (sa + u_st) % r
        sb = (sb + v_st) % r
        walk_ops += 1
        if cur_start is None:
            tid += 1
            continue
        hit_dp, tlen, pt, tag_hi, aa, bb = walk_one_trail_ec(cur_start, sa, sb, P, Q, a, p, r, d)
        walk_ops += tlen
        if hit_dp:
            trails.append((tid, tlen, pt, tag_hi, aa, bb))
            prev = full_table.get(pt)
            if prev is not None:
                otid, oa, ob = prev
                db = (bb - ob) % r
                if db != 0:
                    n_rec = ((oa - aa) * pow(db, -1, r)) % r
                    return trails, walk_ops, aborted, n_rec
            else:
                full_table[pt] = (tid, aa, bb)
        else:
            aborted += 1
        tid += 1


def eval_truncated_rewalk(trails, walk_ops, h, r, p_bits, r_bits):
    """Exact evaluator for h-bit truncated DP table with confirm-by-rewalk.
    Also computes the exact store-(a, b) alternative (confirming via [n_cand]P == Q).
    """
    max_tid = trails[-1][0]
    seed_bits = max(1, (max_tid + 1).bit_length())
    peak_entries = len(trails) - 1  # entries stored before the winning collision trail

    if h == "full":
        # Full-label table storing exact compressed point (p_bits + 1) + (a, b) (2*r_bits)
        # (and full-label with rewalk would store (p_bits + 1 + seed_bits) per entry)
        bits_full_ab = peak_entries * (p_bits + 1 + 2 * r_bits)
        bits_full_rewalk = peak_entries * (p_bits + 1 + seed_bits)
        # Final winning trail recovers n directly from stored (a, b)
        return {
            "total_ops_rewalk": walk_ops,
            "confirm_ops_rewalk": 0,
            "total_ops_ab": walk_ops,
            "confirm_ops_ab": 0,
            "false_collisions": 0,
            "peak_entries": peak_entries,
            "seed_bits": seed_bits,
            "bits_rewalk": bits_full_rewalk,
            "bits_ab": bits_full_ab,
        }

    mask_h = (1 << h) - 1
    buckets = {}
    confirm_ops_rewalk = 0
    confirm_ops_ab = 0
    false_hits = 0
    n_rec = None
    solved = False

    # Cost of scalar verification [n_cand]P == Q in store-(a, b) mode (~1.5 * r_bits)
    for tid, tlen, pt, tag_hi, aa, bb in trails:
        th = tag_hi & mask_h
        bkt = buckets.get(th)
        if bkt is not None:
            for otid, otlen, opt, oa, ob in bkt:
                # Mode 1 (confirm by re-walking stored trail otid from R_init + (otid+1)*S_step):
                # Re-computing R_init + (otid+1)*S_step costs ec_mul_cost(otid+1) + 1 add, then otlen walk steps!
                rewalk_cost = ec_mul_cost(otid + 1) + 1 + otlen
                confirm_ops_rewalk += rewalk_cost
                # Mode 2 (store (a, b) in table, confirm candidate scalar n_cand via [n_cand]P == Q):
                db = (bb - ob) % r
                if db != 0:
                    n_cand = ((oa - aa) * pow(db, -1, r)) % r
                    confirm_ops_ab += ec_mul_cost(n_cand)
                if opt == pt and db != 0:
                    n_rec = ((oa - aa) * pow(db, -1, r)) % r
                    solved = True
                    break
                else:
                    false_hits += 1
            if solved:
                break
            bkt.append((tid, tlen, pt, aa, bb))
        else:
            buckets[th] = [(tid, tlen, pt, aa, bb)]

    assert solved and n_rec is not None
    return {
        "total_ops_rewalk": walk_ops + confirm_ops_rewalk,
        "confirm_ops_rewalk": confirm_ops_rewalk,
        "total_ops_ab": walk_ops + confirm_ops_ab,
        "confirm_ops_ab": confirm_ops_ab,
        "false_collisions": false_hits,
        "peak_entries": peak_entries,
        "seed_bits": seed_bits,
        "bits_rewalk": peak_entries * (h + seed_bits),
        "bits_ab": peak_entries * (h + 2 * r_bits),
        "n_rec": n_rec,
    }


def live_truncated_rewalk_ec(P, Q, a, p, r, d, h, a_init, b_init, R_init, u_st, v_st, S_step):
    """Literal unshared live-EC implementation of truncated-label DP-rho with live re-walking
    on EVERY tag collision (used to cross-check eval_truncated_rewalk bit-for-bit!).
    """
    mask_h = (1 << h) - 1
    buckets = {}  # tag_h -> list of tid ONLY (proving no full point or (a,b) stored!)
    cur_start = R_init
    sa, sb = a_init, b_init
    tid = 0
    walk_ops = 0
    confirm_ops = 0
    false_hits = 0
    entries = 0
    while True:
        cur_start = ec_add(cur_start, S_step, a, p)
        sa = (sa + u_st) % r
        sb = (sb + v_st) % r
        walk_ops += 1
        if cur_start is None:
            tid += 1
            continue
        hit_dp, tlen, pt, tag_hi, aa, bb = walk_one_trail_ec(cur_start, sa, sb, P, Q, a, p, r, d)
        walk_ops += tlen
        if hit_dp:
            th = tag_hi & mask_h
            bkt = buckets.get(th)
            if bkt is not None:
                for otid in bkt:
                    # Re-walk stored trail otid LIVE on E(F_p) from ONLY its integer seed otid!
                    o_start = ec_add(R_init, ec_mul(otid + 1, S_step, a, p), a, p)
                    oa0 = (a_init + (otid + 1) * u_st) % r
                    ob0 = (b_init + (otid + 1) * v_st) % r
                    ohit, otlen, opt, _, oa, ob = walk_one_trail_ec(o_start, oa0, ob0, P, Q, a, p, r, d)
                    assert ohit
                    confirm_ops += ec_mul_cost(otid + 1) + 1 + otlen
                    db = (bb - ob) % r
                    if opt == pt and db != 0:
                        n_rec = ((oa - aa) * pow(db, -1, r)) % r
                        return walk_ops + confirm_ops, confirm_ops, false_hits, entries, n_rec
                    false_hits += 1
                bkt.append(tid)
            else:
                buckets[th] = [tid]
            entries += 1
        tid += 1


# ---------------------------------------------------------------------------
# 3. Fits: bits_stored vs time (exponential model T/sqrt(r) = a + c * 2^(-h))
# ---------------------------------------------------------------------------
def fit_exp_bits_vs_time(h_vals, mean_T_norm_vals):
    """Exact linear least squares of T(h)/sqrt(r) = a_inf + c_0 * 2^(-h)."""
    xs = [2.0 ** (-h) for h in h_vals]
    ys = list(mean_T_norm_vals)
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    c0 = num / den
    a_inf = my - c0 * mx
    rmse = math.sqrt(sum((y - (a_inf + c0 * x)) ** 2 for x, y in zip(xs, ys)) / n)
    return {"a_inf": round(a_inf, 4), "c0": round(c0, 2), "rmse": round(rmse, 4)}


# ---------------------------------------------------------------------------
# 4. Exact Small-r Bit-State Optimum (r in {5,7,11,13}, b in {1..5}):
#    TWO independent exhaustive DP implementations + constructive FSM simulator
#    + brute-force all-merges check on small cells!
# ---------------------------------------------------------------------------
def dp_impl1_forward_partitions(r, b, T, width_fn, exhaustive_merges=False):
    """Implementation 1: Forward Exhaustive Reachable-Partition DP.
    Tracks canonical sorted tuples of occupied bucket sizes summing to r with len <= 2^b.
    """
    K = 1 << b
    frontier = {(r,)}

    def all_merges_to_K(arr, cap):
        """Brute-force enumerate all ways to merge elements of arr until len <= cap."""
        if len(arr) <= cap:
            return {tuple(sorted(arr))}
        res = set()
        seen_pair = set()
        n = len(arr)
        for i in range(n):
            for j in range(i + 1, n):
                pair = (arr[i], arr[j])
                if pair in seen_pair:
                    continue
                seen_pair.add(pair)
                nxt_arr = [arr[m] for m in range(n) if m != i and m != j] + [arr[i] + arr[j]]
                res |= all_merges_to_K(nxt_arr, cap)
        return res

    for t in range(1, T + 1):
        w = width_fn(t)
        nxt = set()
        for part in frontier:
            non_sing_idx = [i for i, c in enumerate(part) if c >= 2]
            n_sing = len(part) - len(non_sing_idx)
            choices = []
            for idx in non_sing_idx:
                c = part[idx]
                opts = []
                seen_o = set()
                for q in range(0, min(w, c) + 1):
                    rem = c - q
                    pcs = tuple(sorted(([1] * q) + ([rem] if rem > 0 else [])))
                    if pcs not in seen_o:
                        seen_o.add(pcs)
                        opts.append(pcs)
                choices.append(opts)

            def recurse(pos, acc):
                if pos == len(non_sing_idx):
                    full = sorted(([1] * n_sing) + acc)
                    if len(full) <= K:
                        nxt.add(tuple(full))
                    elif exhaustive_merges:
                        nxt.update(all_merges_to_K(full, K))
                    else:
                        merged = list(full[: K - 1]) + [sum(full[K - 1 :])]
                        nxt.add(tuple(sorted(merged)))
                    return
                for opt in choices[pos]:
                    recurse(pos + 1, acc + list(opt))

            recurse(0, [])
        frontier = nxt
    return max(len(part) for part in frontier)


def dp_impl2_backward_bellman(r, b, T, width_fn):
    """Implementation 2: Independent Backward Bellman Value-Iteration DP."""
    K = 1 << b

    @lru_cache(maxsize=None)
    def V(step, n_rem, slots_rem):
        if n_rem == 0 or slots_rem == 0:
            return 0
        if n_rem == 1 or slots_rem == 1 or step > T:
            return 1
        w = width_fn(step)
        best = 1
        for q in range(0, min(w, n_rem) + 1):
            for s_hit in range(0, min(q, slots_rem) + 1):
                val = s_hit + V(step + 1, n_rem - s_hit, slots_rem - s_hit)
                if val > best:
                    best = val
        return best

    return V(1, r, K)


def synthesize_and_simulate_fsm(r, b, T, width_fn):
    """Constructive verifier: synthesizes an explicit b-bit finite-state strategy
    and executes it directly on every secret n in {0, ..., r-1}.
    """
    K = 1 << b
    next_to_test = 0
    next_free_state = 1
    query_table = []
    for t in range(1, T + 1):
        w = width_fn(t)
        avail_slots = K - next_free_state
        n_test = min(w, avail_slots, max(0, r - 1 - next_to_test))
        tested = list(range(next_to_test, next_to_test + n_test))
        next_to_test += n_test
        next_free_state += n_test
        query_table.append(tested)
    state_buckets = {s: [] for s in range(K)}
    for n in range(r):
        s = 0
        slot_offset = 1
        for t_idx in range(T):
            tested = query_table[t_idx]
            if s == 0 and n in tested:
                s = slot_offset + tested.index(n)
            slot_offset += len(tested)
        state_buckets[s].append(n)
    return sum(1 for bkt in state_buckets.values() if bkt)


def run_small_r_bitstate_dp():
    regimes = {
        "single_eq_w1": lambda t: 1,
        "two_slot_w2": lambda t: 2,
        "shoup_wt": lambda t: t + 1,
    }
    r_vals = (5, 7, 11, 13)
    b_vals = (1, 2, 3, 4, 5)
    T_vals = (1, 2, 3, 4, 5, 6)

    tables = {}
    total_cells = 0
    exhaustive_merge_cells = 0

    for rname, wfn in regimes.items():
        tables[rname] = {}
        for r in r_vals:
            tables[rname][str(r)] = {}
            for b in b_vals:
                tables[rname][str(r)][str(b)] = {}
                for T in T_vals:
                    v1 = dp_impl1_forward_partitions(r, b, T, wfn, exhaustive_merges=False)
                    v2 = dp_impl2_backward_bellman(r, b, T, wfn)
                    v3 = synthesize_and_simulate_fsm(r, b, T, wfn)
                    assert v1 == v2 == v3, f"DP mismatch {rname} r={r} b={b} T={T}: {v1},{v2},{v3}"
                    if r <= 7 and b <= 3 and T <= 3:
                        v_exh = dp_impl1_forward_partitions(r, b, T, wfn, exhaustive_merges=True)
                        assert v_exh == v1, f"Exhaustive merge mismatch {rname} r={r} b={b} T={T}"
                        exhaustive_merge_cells += 1
                    tables[rname][str(r)][str(b)][str(T)] = {
                        "solved": v1,
                        "prob": round(v1 / r, 6),
                    }
                    total_cells += 1

    # Highlight minimum bits b* to match unconstrained T=4 Shoup optimum (100% solve for all r<=13!)
    min_bits_full_solve = {}
    for r in r_vals:
        for b in b_vals:
            if tables["shoup_wt"][str(r)][str(b)]["4"]["solved"] == r:
                min_bits_full_solve[str(r)] = {
                    "min_bits_b_star": b,
                    "ceil_log2_r": math.ceil(math.log2(r)),
                }
                assert b == math.ceil(math.log2(r))
                break

    return {
        "r_values": list(r_vals),
        "b_values": list(b_vals),
        "T_values": list(T_vals),
        "total_dp_cells_verified": total_cells,
        "exhaustive_all_merges_cells_verified": exhaustive_merge_cells,
        "all_implementations_identical": True,
        "min_bits_full_solve_T4_shoup": min_bits_full_solve,
        "tables": tables,
    }


# ---------------------------------------------------------------------------
# 5. Main Benchmark & Verification Runner
# ---------------------------------------------------------------------------
def run_all(verbose=True):
    t_start = time.perf_counter()

    certified_curves = [certify_curve(cfg) for cfg in CURVES]
    small_r_dp = run_small_r_bitstate_dp()
    if verbose:
        print(
            f"[Small-r DP] Verified {small_r_dp['total_dp_cells_verified']} cells "
            f"(2 independent DPs + FSM + {small_r_dp['exhaustive_all_merges_cells_verified']} exhaustive-merge checks) "
            f"in {time.perf_counter()-t_start:.2f}s",
            file=sys.stderr,
            flush=True,
        )

    dense_cells = []
    coarse_cells = []
    bits_vs_time_fits = {}
    frontier_summary = {}
    total_verified_scalars = 0
    live_rewalk_crosschecks = 0

    for cfg in CURVES:
        bits = cfg["bits"]
        p, a, b, r, P = cfg["p"], cfg["a"], cfg["b"], cfg["r"], cfg["P"]
        sqrt_r = math.sqrt(r)
        p_bits = p.bit_length()
        r_bits = r.bit_length()
        rng = random.Random(MASTER_SEED + bits)
        tc0 = time.perf_counter()

        # Generate N_TARGETS deterministic random instances (n_true, Q, R_init, S_step)
        instances = []
        for _ in range(N_TARGETS):
            n_true = rng.randrange(2, r - 1)
            Q = ec_mul(n_true, P, a, p)
            a_in = rng.randrange(2, r - 1)
            b_in = rng.randrange(2, r - 1)
            R_in = ec_add(ec_mul(a_in, P, a, p), ec_mul(b_in, Q, a, p), a, p)
            u_st = rng.randrange(2, r - 1)
            v_st = rng.randrange(2, r - 1)
            S_step = ec_add(ec_mul(u_st, P, a, p), ec_mul(v_st, Q, a, p), a, p)
            instances.append((n_true, Q, a_in, b_in, R_in, u_st, v_st, S_step))

        # Run BOTH dense-DP (d_dense, ~300 DPs) and coarse-DP (d_coarse, ~40 DPs) sweeps
        per_sweep_results = {}
        for sweep_name, d_val in (("dense", cfg["d_dense"]), ("coarse", cfg["d_coarse"])):
            runs = []
            for idx_t, (n_true, Q, a_in, b_in, R_in, u_st, v_st, S_step) in enumerate(instances):
                trails, walk_ops, aborted, n_rec = collect_trails_until_collision(
                    P, Q, a, p, r, d_val, a_in, b_in, R_in, u_st, v_st, S_step
                )
                assert n_rec == n_true and ec_mul(n_rec, P, a, p) == Q
                runs.append((idx_t, n_true, Q, trails, walk_ops, aborted, n_rec, a_in, b_in, R_in, u_st, v_st, S_step))

            # Full-label baseline for this sweep
            full_stats = [eval_truncated_rewalk(tr, wo, "full", r, p_bits, r_bits) for _, _, _, tr, wo, _, _, *_ in runs]
            full_mean_T_norm = statistics.mean(x["total_ops_rewalk"] for x in full_stats) / sqrt_r
            full_mean_bits_ab = statistics.mean(x["bits_ab"] for x in full_stats)
            full_mean_bits_rewalk = statistics.mean(x["bits_rewalk"] for x in full_stats)

            # Live rewalk cross-check budget (on dense sweep)
            n_live = {24: 4, 28: 2, 32: 1}[bits] if sweep_name == "dense" else 0

            sweep_rows = []
            for h in list(H_WIDTHS) + ["full"]:
                row_stats = []
                for idx_t, n_true, Q, trails, walk_ops, aborted, n_rec, a_in, b_in, R_in, u_st, v_st, S_step in runs:
                    st = eval_truncated_rewalk(trails, walk_ops, h, r, p_bits, r_bits)
                    if h != "full":
                        assert st["n_rec"] == n_true and ec_mul(st["n_rec"], P, a, p) == Q
                    else:
                        assert ec_mul(n_rec, P, a, p) == Q
                    total_verified_scalars += 1
                    row_stats.append(st)

                    if h != "full" and idx_t < n_live:
                        l_tot, l_conf, l_fc, l_ent, l_n = live_truncated_rewalk_ec(
                            P, Q, a, p, r, d_val, h, a_in, b_in, R_in, u_st, v_st, S_step
                        )
                        assert (l_tot, l_conf, l_fc, l_ent, l_n) == (
                            st["total_ops_rewalk"],
                            st["confirm_ops_rewalk"],
                            st["false_collisions"],
                            st["peak_entries"],
                            st["n_rec"],
                        ), f"Live rewalk mismatch bits={bits} h={h} t={idx_t}"
                        live_rewalk_crosschecks += 1

                mean_T_rewalk = statistics.mean(x["total_ops_rewalk"] for x in row_stats)
                med_T_rewalk = statistics.median(x["total_ops_rewalk"] for x in row_stats)
                mean_conf_rewalk = statistics.mean(x["confirm_ops_rewalk"] for x in row_stats)
                mean_T_ab = statistics.mean(x["total_ops_ab"] for x in row_stats)
                mean_conf_ab = statistics.mean(x["confirm_ops_ab"] for x in row_stats)
                mean_fc = statistics.mean(x["false_collisions"] for x in row_stats)
                mean_entries = statistics.mean(x["peak_entries"] for x in row_stats)
                fc_rate_per_dp = mean_fc / mean_entries if mean_entries > 0 else 0.0
                mean_bits_rewalk = statistics.mean(x["bits_rewalk"] for x in row_stats)
                mean_bits_ab = statistics.mean(x["bits_ab"] for x in row_stats)
                T_norm_rewalk = mean_T_rewalk / sqrt_r
                ratio_vs_full = T_norm_rewalk / full_mean_T_norm
                # Information-theoretic transcript count log2(C(T, 2) / r)
                cT2_over_r = (mean_T_rewalk * (mean_T_rewalk - 1) / 2.0) / r
                it_log2_cT2_r = math.log2(cT2_over_r) if cT2_over_r > 0 else 0.0

                row = {
                    "bits": bits,
                    "r": r,
                    "sweep": sweep_name,
                    "d": d_val,
                    "inv_theta": 1 << d_val,
                    "h": h,
                    "n_targets": N_TARGETS,
                    "mean_peak_entries": round(mean_entries, 2),
                    "mean_false_collisions": round(mean_fc, 3),
                    "false_collision_rate_per_dp": round(fc_rate_per_dp, 4),
                    "mean_T_rewalk": round(mean_T_rewalk, 2),
                    "median_T_rewalk": round(med_T_rewalk, 2),
                    "mean_T_over_sqrt_r_rewalk": round(T_norm_rewalk, 4),
                    "mean_confirm_ops_rewalk": round(mean_conf_rewalk, 2),
                    "mean_confirm_over_sqrt_r_rewalk": round(mean_conf_rewalk / sqrt_r, 4),
                    "ratio_vs_full_table": round(ratio_vs_full, 4),
                    "within_1_5x_full": ratio_vs_full <= 1.5,
                    "mean_bits_rewalk": round(mean_bits_rewalk, 1),
                    "bits_rewalk_over_log2_r": round(mean_bits_rewalk / r_bits, 2),
                    "mean_T_over_sqrt_r_ab": round(mean_T_ab / sqrt_r, 4),
                    "mean_confirm_ops_ab": round(mean_conf_ab, 2),
                    "mean_bits_ab": round(mean_bits_ab, 1),
                    "log2_C_T_2_over_r": round(it_log2_cT2_r, 4),
                }
                sweep_rows.append(row)

            per_sweep_results[sweep_name] = {
                "rows": sweep_rows,
                "full_mean_T_norm": round(full_mean_T_norm, 4),
                "full_mean_bits_ab": round(full_mean_bits_ab, 1),
                "full_mean_bits_rewalk": round(full_mean_bits_rewalk, 1),
            }
            if sweep_name == "dense":
                dense_cells.extend(sweep_rows)
            else:
                coarse_cells.extend(sweep_rows)

        # Fit bits_stored vs time on dense sweep (h in H_WIDTHS)
        d_rows_h = [x for x in per_sweep_results["dense"]["rows"] if x["h"] != "full"]
        bits_vs_time_fits[str(bits)] = fit_exp_bits_vs_time(
            [x["h"] for x in d_rows_h],
            [x["mean_T_over_sqrt_r_rewalk"] for x in d_rows_h],
        )

        # Find smallest memory (in bits) staying within 1.5x of dense full-label baseline!
        dense_full_T = per_sweep_results["dense"]["full_mean_T_norm"]
        dense_qual = [x for x in d_rows_h if x["mean_T_over_sqrt_r_rewalk"] <= 1.5 * dense_full_T]
        best_dense = min(dense_qual, key=lambda x: x["mean_bits_rewalk"])

        all_qual = [
            x
            for x in (per_sweep_results["dense"]["rows"] + per_sweep_results["coarse"]["rows"])
            if x["h"] != "full" and x["mean_T_over_sqrt_r_rewalk"] <= 1.5 * dense_full_T
        ]
        best_overall = min(all_qual, key=lambda x: x["mean_bits_rewalk"])

        frontier_summary[str(bits)] = {
            "dense_full_T_over_sqrt_r": dense_full_T,
            "dense_full_bits_ab": per_sweep_results["dense"]["full_mean_bits_ab"],
            "dense_min_h_within_1_5x": best_dense["h"],
            "dense_min_bits_within_1_5x": best_dense["mean_bits_rewalk"],
            "dense_min_T_over_sqrt_r": best_dense["mean_T_over_sqrt_r_rewalk"],
            "pareto_min_sweep": best_overall["sweep"],
            "pareto_min_h": best_overall["h"],
            "pareto_min_bits_within_1_5x": best_overall["mean_bits_rewalk"],
            "pareto_min_bits_over_log2_r": best_overall["bits_rewalk_over_log2_r"],
            "pareto_min_T_over_sqrt_r": best_overall["mean_T_over_sqrt_r_rewalk"],
            "pareto_ratio_vs_dense_full": round(best_overall["mean_T_over_sqrt_r_rewalk"] / dense_full_T, 4),
            "compression_vs_dense_full_ab": round(
                per_sweep_results["dense"]["full_mean_bits_ab"] / best_overall["mean_bits_rewalk"], 2
            ),
            "log2_C_T_2_over_r_at_pareto": best_overall["log2_C_T_2_over_r"],
        }

        if verbose:
            dt = time.perf_counter() - tc0
            fs = frontier_summary[str(bits)]
            print(
                f"[{bits}-bit] done in {dt:.2f}s | dense full={dense_full_T:.3f} "
                f"| dense min<=1.5x: h={fs['dense_min_h_within_1_5x']} ({fs['dense_min_bits_within_1_5x']:.0f} bits) "
                f"| pareto min<=1.5x: {fs['pareto_min_sweep']} h={fs['pareto_min_h']} "
                f"({fs['pareto_min_bits_within_1_5x']:.0f} bits = {fs['pareto_min_bits_over_log2_r']:.1f}*log2(r), "
                f"{fs['compression_vs_dense_full_ab']:.1f}x compression, ratio={fs['pareto_ratio_vs_dense_full']:.3f}x)",
                file=sys.stderr,
                flush=True,
            )

    elapsed = round(time.perf_counter() - t_start, 2)

    full_results = {
        "task": "T-1150",
        "master_seed": MASTER_SEED,
        "n_targets_per_cell": N_TARGETS,
        "h_widths": list(H_WIDTHS),
        "certified_curves": certified_curves,
        "total_verified_scalars": total_verified_scalars,
        "live_rewalk_crosschecks_passed": live_rewalk_crosschecks,
        "dense_cells": dense_cells,
        "coarse_cells": coarse_cells,
        "bits_vs_time_fits": bits_vs_time_fits,
        "frontier_summary": frontier_summary,
        "small_r_bitstate_dp": small_r_dp,
        "elapsed_seconds": elapsed,
    }

    compact = {
        "task": "T-1150",
        "curves_certified": len(certified_curves),
        "bits": [c["bits"] for c in certified_curves],
        "h_widths_count": len(H_WIDTHS),
        "n_targets_per_cell": N_TARGETS,
        "total_verified_scalars": total_verified_scalars,
        "live_rewalk_crosschecks_passed": live_rewalk_crosschecks,
        "dense_min_h_within_1_5x": {k: v["dense_min_h_within_1_5x"] for k, v in frontier_summary.items()},
        "pareto_min_bits_within_1_5x": {k: v["pareto_min_bits_within_1_5x"] for k, v in frontier_summary.items()},
        "pareto_bits_over_log2_r": {k: v["pareto_min_bits_over_log2_r"] for k, v in frontier_summary.items()},
        "bits_vs_time_fit_rmse": {k: v["rmse"] for k, v in bits_vs_time_fits.items()},
        "small_r_dp_cells_verified": small_r_dp["total_dp_cells_verified"],
        "small_r_exhaustive_merge_checks": small_r_dp["exhaustive_all_merges_cells_verified"],
        "small_r_min_bits_T4_shoup": {k: v["min_bits_b_star"] for k, v in small_r_dp["min_bits_full_solve_T4_shoup"].items()},
    }
    return full_results, compact


def main():
    write_flag = "--write" in sys.argv
    quiet_flag = "--quiet" in sys.argv
    full_results, compact = run_all(verbose=not quiet_flag)

    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "t1150_results.json")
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
        assert a_cmp == b_cmp, "Saved t1150_results.json does not match recomputed results!"
        if not quiet_flag:
            print("Verified verbatim match with saved t1150_results.json!", file=sys.stderr, flush=True)

    print(json.dumps(compact, sort_keys=True))


if __name__ == "__main__":
    main()

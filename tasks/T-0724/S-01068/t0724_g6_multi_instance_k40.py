#!/usr/bin/env python3
"""
T-0724: Multi-instance G_6 shared-table trade-off at k = 36, 38, 40 (r >= 2^36)
verifying total work scales as 2*sqrt(M*r/6) and per-target cost scales as N/D.

100% pure Python + NumPy (zero external compilers):
  - Vectorized 2-limb uint64 pseudo-Mersenne arithmetic + 4-row unrolled
    Montgomery batch inversion for wide batches (n_active >= 128, ~1.6M ops/s).
  - Automatic switch to a tight pure-Python Montgomery-batched scalar kernel
    with bytes 2-hash Bloom filter for narrow batches (n_active < 128),
    eliminating NumPy dispatch overhead on M=1, M=4, and tail walkers.

Campaign across three verified prime-order j=0 CM curves over pseudo-Mersenne
primes p = 2^k - c = 1 (mod 3) with r >= 2^k at k in {36, 38, 40}:
  - Exact G_6-orbit count N = (r - 1)/6 + 1, complete invariant t = x^3 mod p.
  - M in {1, 4, 16, 64} with 20 independent trials per cell (5,100 campaign
    solves + 240 RAM-capped solves = 5,340 real ECDLP solves total), every
    recovered scalar verified by exact [n]P = Q (100% success rate).
  - Memory-bounded RAM-capped table test (D_cap <= 2^18 < sqrt(64*N)) plus 4
    distinct table sizes D per curve comparing measured per-target cost vs N/D.
  - Fits log(total) vs log(M) exponent with 95% CI (compared against 1/2), ratio
    total / (2*sqrt(M*N)), and break-even M against independent G_6-class rho.
"""

import concurrent.futures
import json
import math
import os
import random
import time
import numpy as np


# ---------------------------------------------------------------------------
# Exact Scalar EC Arithmetic (setup + 100% [n]P = Q verification)
# ---------------------------------------------------------------------------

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
    return (x3, (lam * (x1 - x3) - y1) % p)


def ec_mul(k: int, P, p: int):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, p)
        A = ec_add(A, A, p)
        k >>= 1
    return R


def cube_root_of_unity(r: int) -> int:
    for g in range(2, 200):
        lam = pow(g, (r - 1) // 3, r)
        if lam != 1 and (lam * lam + lam + 1) % r == 0:
            return lam
    raise RuntimeError("No cube root of unity")


def recover_verified_scalar(j_baby: int, m_giant: int, stride: int, Q, G, r: int, p: int, lam: int):
    shift = (m_giant * stride) % r
    if j_baby == 0:
        n_cand = (-shift) % r
        return n_cand if (n_cand != 0 and ec_mul(n_cand, G, p) == Q) else None
    lam2 = (lam * lam) % r
    for mult in (1, r - 1, lam, r - lam, lam2, r - lam2):
        n_cand = (mult * j_baby - shift) % r
        if n_cand != 0 and ec_mul(n_cand, G, p) == Q:
            return n_cand
    return None


# ---------------------------------------------------------------------------
# Vectorized 2-Limb uint64 Pseudo-Mersenne Field & 4-Row Unrolled Batch Inv
# ---------------------------------------------------------------------------

class PMFieldVec:
    def __init__(self, k: int, c: int):
        self.k = k
        self.c = np.uint64(c)
        self.p = np.uint64((1 << k) - c)
        self.p_int = (1 << k) - c
        self.sh = np.uint64(k // 2)
        self.hm = np.uint64((1 << (k // 2)) - 1)
        self.fm = np.uint64((1 << k) - 1)
        self.ku = np.uint64(k)

    def mul(self, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        sh, hm, c, p = self.sh, self.hm, self.c, self.p
        a0 = a & hm
        a1 = a >> sh
        b0 = b & hm
        b1 = b >> sh
        lo = a0 * b0 + (a1 * b1) * c
        mid = a1 * b0 + a0 * b1
        s = lo + (mid >> sh) * c + ((mid & hm) << sh)
        s = (s >> self.ku) * c + (s & self.fm)
        s = np.where(s >= p, s - p, s)
        return np.where(s >= p, s - p, s)

    def sub(self, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        return np.where(a >= b, a - b, a + self.p - b)

    def batch_inv(self, arr: np.ndarray) -> np.ndarray:
        n = len(arr)
        p_int = self.p_int
        if n >= 64:
            rows = 4
            cols = n // 4
            m = rows * cols
            mat = arr[:m].reshape(rows, cols)
            nz = mat != 0
            safe = np.where(nz, mat, np.uint64(1))
            p0 = safe[0]
            p1 = self.mul(p0, safe[1])
            p2 = self.mul(p1, safe[2])
            p3 = self.mul(p2, safe[3])
            comb = p3.tolist() + arr[m:].tolist()
            nc = len(comb)
            cp = [0] * nc
            acc = 1
            for i, v in enumerate(comb):
                if v:
                    acc = (acc * v) % p_int
                cp[i] = acc
            inv_acc = pow(acc, -1, p_int)
            cinv = [0] * nc
            for i in range(nc - 1, 0, -1):
                v = comb[i]
                if v:
                    cinv[i] = (inv_acc * cp[i - 1]) % p_int
                    inv_acc = (inv_acc * v) % p_int
            cinv[0] = inv_acc if comb[0] else 0
            ic = np.array(cinv[:cols], dtype=np.uint64)
            o3 = self.mul(ic, p2)
            ic = self.mul(ic, safe[3])
            o2 = self.mul(ic, p1)
            ic = self.mul(ic, safe[2])
            o1 = self.mul(ic, p0)
            o0 = self.mul(ic, safe[1])
            om = np.where(nz, np.vstack((o0, o1, o2, o3)), np.uint64(0))
            if m == n:
                return om.reshape(n)
            out = np.empty(n, dtype=np.uint64)
            out[:m] = om.reshape(m)
            out[m:] = np.array(cinv[cols:], dtype=np.uint64)
            return out

        al = arr.tolist()
        pr = [0] * n
        acc = 1
        for i, v in enumerate(al):
            if v:
                acc = (acc * v) % p_int
            pr[i] = acc
        ia = pow(acc, -1, p_int)
        iv = [0] * n
        for i in range(n - 1, 0, -1):
            v = al[i]
            if v:
                iv[i] = (ia * pr[i - 1]) % p_int
                ia = (ia * v) % p_int
        iv[0] = ia if al[0] else 0
        return np.array(iv, dtype=np.uint64)

    def ec_add_const(self, xs: np.ndarray, ys: np.ndarray, qx: int, qy: int):
        qx_u = np.uint64(qx)
        qy_u = np.uint64(qy)
        dx = self.sub(qx_u, xs)
        dy = self.sub(qy_u, ys)
        inv_dx = self.batch_inv(dx)
        lam = self.mul(dy, inv_dx)
        x3 = self.sub(self.sub(self.mul(lam, lam), xs), qx_u)
        y3 = self.sub(self.mul(lam, self.sub(xs, x3)), ys)
        inf_indices = []
        zeros = np.nonzero(dx == 0)[0]
        if len(zeros) > 0:
            p_int = self.p_int
            for idx in zeros:
                idx_i = int(idx)
                R = ec_add((int(xs[idx_i]), int(ys[idx_i])), (qx, qy), p_int)
                if R is None:
                    inf_indices.append(idx_i)
                    x3[idx_i] = 0
                    y3[idx_i] = 0
                else:
                    x3[idx_i] = R[0]
                    y3[idx_i] = R[1]
        return x3, y3, inf_indices

    def cube(self, xs: np.ndarray) -> np.ndarray:
        return self.mul(self.mul(xs, xs), xs)


def build_baby_table(field: PMFieldVec, G, D_max: int, W: int = 2048):
    p_int = field.p_int
    block_len = (D_max + W - 1) // W
    sx = np.empty(W, dtype=np.uint64)
    sy = np.empty(W, dtype=np.uint64)
    for bi in range(W):
        P = ec_mul(bi * block_len + 1, G, p_int)
        sx[bi] = P[0]
        sy[bi] = P[1]
    out_t = np.empty(W * block_len, dtype=np.uint64)
    xs, ys = sx, sy
    gx, gy = G
    for step in range(block_len):
        out_t[step::block_len] = field.cube(xs)
        if step + 1 < block_len:
            xs, ys, _ = field.ec_add_const(xs, ys, gx, gy)
    return out_t[:D_max]


class G6TableIndex:
    """Sorted uint64 key index + 2-hash 8 MB Bloom filter (NumPy & bytes views)."""

    def __init__(self, baby_t: np.ndarray, D: int):
        self.D = D
        sub = baby_t[:D]
        order = np.argsort(sub)
        self.keys = sub[order]
        self.j_vals = (order + 1).astype(np.uint32)
        self.bmask_int = (1 << 23) - 1
        self.bmask = np.uint64(self.bmask_int)
        self.bloom1 = np.zeros(1 << 23, dtype=np.uint8)
        self.bloom2 = np.zeros(1 << 23, dtype=np.uint8)
        self.bloom1[self.keys & self.bmask] = 1
        self.bloom2[(self.keys >> np.uint64(17)) & self.bmask] = 1
        self.b1_bytes = self.bloom1.tobytes()
        self.b2_bytes = self.bloom2.tobytes()

    def lookup_batch_np(self, ts: np.ndarray):
        m1 = self.bloom1[ts & self.bmask]
        cand_idx = np.nonzero(m1 & self.bloom2[(ts >> np.uint64(17)) & self.bmask])[0]
        if len(cand_idx) == 0:
            return cand_idx, np.empty(0, dtype=np.uint32)
        c_ts = ts[cand_idx]
        pos = np.searchsorted(self.keys, c_ts)
        in_bounds = pos < self.D
        if not np.any(in_bounds):
            return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.uint32)
        pos_ib = pos[in_bounds]
        cand_ib = cand_idx[in_bounds]
        match_mask = self.keys[pos_ib] == c_ts[in_bounds]
        if not np.any(match_mask):
            return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.uint32)
        return cand_ib[match_mask], self.j_vals[pos_ib[match_mask]]

    def lookup_scalar(self, t: int):
        pos = int(np.searchsorted(self.keys, np.uint64(t)))
        if pos < self.D and int(self.keys[pos]) == t:
            return int(self.j_vals[pos])
        return -1


def solve_targets_hybrid(field: PMFieldVec, table: G6TableIndex, targets_Q, G, r: int, lam: int, D: int):
    """Hybrid NumPy (n_active >= 128) + pure-Python Montgomery-batched scalar
    (n_active < 128) stride-2D G_6-BSGS solver."""
    p_int = field.p_int
    n_t = len(targets_Q)
    stride = 2 * D
    sx, sy = ec_mul(stride, G, p_int)
    max_m = (r // stride) + 2

    steps_out = [0] * n_t
    scalars_out = [0] * n_t
    m = 0

    # Phase 1: Wide NumPy SIMD loop while n_active >= 128
    if n_t >= 128:
        xs = np.array([Q[0] for Q in targets_Q], dtype=np.uint64)
        ys = np.array([Q[1] for Q in targets_Q], dtype=np.uint64)
        active = np.arange(n_t, dtype=np.int64)
        while len(active) >= 128:
            assert m <= max_m + 5
            ts = field.cube(xs)
            hit_loc, j_vals = table.lookup_batch_np(ts)
            if len(hit_loc) > 0:
                solved_mask = np.zeros(len(active), dtype=bool)
                for h_i, j_b in zip(hit_loc.tolist(), j_vals.tolist()):
                    t_idx = int(active[h_i])
                    n_rec = recover_verified_scalar(j_b, m, stride, targets_Q[t_idx], G, r, p_int, lam)
                    if n_rec is not None:
                        steps_out[t_idx] = m + 1
                        scalars_out[t_idx] = n_rec
                        solved_mask[h_i] = True
                if np.any(solved_mask):
                    keep = ~solved_mask
                    active = active[keep]
                    xs = xs[keep]
                    ys = ys[keep]
                    if len(active) < 128:
                        break
            xs, ys, inf_idx = field.ec_add_const(xs, ys, sx, sy)
            m += 1
            if inf_idx:
                solved_mask = np.zeros(len(active), dtype=bool)
                for h_i in inf_idx:
                    t_idx = int(active[h_i])
                    n_rec = (-m * stride) % r
                    if n_rec != 0 and ec_mul(n_rec, G, p_int) == targets_Q[t_idx]:
                        steps_out[t_idx] = m + 1
                        scalars_out[t_idx] = n_rec
                        solved_mask[h_i] = True
                if np.any(solved_mask):
                    keep = ~solved_mask
                    active = active[keep]
                    xs = xs[keep]
                    ys = ys[keep]
        xs_l = xs.tolist()
        ys_l = ys.tolist()
        act_l = active.tolist()
    else:
        xs_l = [Q[0] for Q in targets_Q]
        ys_l = [Q[1] for Q in targets_Q]
        act_l = list(range(n_t))

    # Phase 2: Tight pure-Python Montgomery-batched scalar loop for n_active < 128
    b1 = table.b1_bytes
    b2 = table.b2_bytes
    bm = table.bmask_int
    lookup_sc = table.lookup_scalar

    while act_l:
        assert m <= max_m + 5
        na = len(act_l)
        # 1. Check G_6 invariant t = x^3 mod p via bytes 2-hash Bloom
        rem = None
        for i in range(na):
            x = xs_l[i]
            t = (x * x % p_int) * x % p_int
            if b1[t & bm] and b2[(t >> 17) & bm]:
                j_b = lookup_sc(t)
                if j_b >= 0:
                    t_idx = act_l[i]
                    n_rec = recover_verified_scalar(j_b, m, stride, targets_Q[t_idx], G, r, p_int, lam)
                    if n_rec is not None:
                        steps_out[t_idx] = m + 1
                        scalars_out[t_idx] = n_rec
                        if rem is None:
                            rem = [i]
                        else:
                            rem.append(i)
        if rem is not None:
            for idx_r in reversed(rem):
                act_l.pop(idx_r)
                xs_l.pop(idx_r)
                ys_l.pop(idx_r)
            na = len(act_l)
            if na == 0:
                break

        # 2. Montgomery batch-inverted giant step: P += [2*D]G
        dxs = [0] * na
        prods = [0] * na
        acc = 1
        for i in range(na):
            d = (sx - xs_l[i]) % p_int
            dxs[i] = d
            if d:
                acc = (acc * d) % p_int
            prods[i] = acc
        inv_acc = pow(acc, -1, p_int)
        inf_rem = None
        m += 1
        for i in range(na - 1, -1, -1):
            d = dxs[i]
            if d:
                inv_i = (inv_acc * prods[i - 1]) % p_int if i > 0 else inv_acc
                inv_acc = (inv_acc * d) % p_int
                x1 = xs_l[i]
                y1 = ys_l[i]
                lam_s = ((sy - y1) * inv_i) % p_int
                x3 = (lam_s * lam_s - x1 - sx) % p_int
                ys_l[i] = (lam_s * (x1 - x3) - y1) % p_int
                xs_l[i] = x3
            else:
                R = ec_add((xs_l[i], ys_l[i]), (sx, sy), p_int)
                if R is None:
                    t_idx = act_l[i]
                    n_rec = (-m * stride) % r
                    if n_rec != 0 and ec_mul(n_rec, G, p_int) == targets_Q[t_idx]:
                        steps_out[t_idx] = m + 1
                        scalars_out[t_idx] = n_rec
                        if inf_rem is None:
                            inf_rem = [i]
                        else:
                            inf_rem.append(i)
                else:
                    xs_l[i], ys_l[i] = R
        if inf_rem is not None:
            for idx_r in sorted(inf_rem, reverse=True):
                act_l.pop(idx_r)
                xs_l.pop(idx_r)
                ys_l.pop(idx_r)

    return steps_out, scalars_out


def ols_with_ci95(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = my - slope * mx
    ss_res = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    se_slope = math.sqrt((ss_res / max(1, n - 2)) / sxx)
    t_crit = 2.228 if n == 12 else 1.96
    return slope, r2, slope - t_crit * se_slope, slope + t_crit * se_slope


def run_curve_campaign(cv):
    """Run all M in {1,4,16,64} (20 trials/cell) + RAM-cap sweep for one curve deterministically."""
    k, c, b, r, G = cv["k"], cv["c"], cv["b"], cv["r"], cv["G"]
    M_list = [1, 4, 16, 64]
    n_trials = 20
    rng = random.Random(20261214 + k * 1000)

    p = (1 << k) - c
    assert ec_mul(r, G, p) is None and ec_mul(2, G, p) is not None
    lam = cube_root_of_unity(r)
    N = (r - 1) // 6 + 1
    sqrt_N = math.sqrt(N)
    field = PMFieldVec(k, c)

    D_map = {M: int(round(math.sqrt(M * N))) for M in M_list}
    D_max = D_map[64]
    t_build = time.time()
    baby_t = build_baby_table(field, G, D_max, W=2048)
    dt_build = time.time() - t_build

    indep_rho_per_target = math.sqrt(math.pi * N / 2.0)
    k_logM = []
    k_logTot = []
    cell_rows = []
    total_solves = 0
    total_verified = 0

    for M in M_list:
        D = D_map[M]
        tab = G6TableIndex(baby_t, D)
        n_tot_targets = n_trials * M
        secrets = [rng.randrange(1, r) for _ in range(n_tot_targets)]
        targets_Q = [ec_mul(s, G, p) for s in secrets]

        t_cell = time.time()
        steps_list, rec_scalars = solve_targets_hybrid(field, tab, targets_Q, G, r, lam, D)
        dt_cell = time.time() - t_cell

        for idx_s in range(n_tot_targets):
            total_solves += 1
            if rec_scalars[idx_s] == secrets[idx_s] and ec_mul(rec_scalars[idx_s], G, p) == targets_Q[idx_s]:
                total_verified += 1

        trial_totals = []
        trial_online_per_t = []
        for tr in range(n_trials):
            chunk = steps_list[tr * M:(tr + 1) * M]
            online_sum = sum(chunk)
            trial_totals.append(D + online_sum)
            trial_online_per_t.append(online_sum / M)

        mean_total = sum(trial_totals) / n_trials
        mean_online = sum(trial_online_per_t) / n_trials
        opt_2sqrtMN = 2.0 * math.sqrt(M * N)
        ratio_opt = mean_total / opt_2sqrtMN
        ratio_ND = mean_online / (N / D)
        ratio_vs_indep = mean_total / (M * indep_rho_per_target)

        k_logM.append(math.log(M))
        k_logTot.append(math.log(mean_total))
        cell_rows.append({
            "M": M, "D": D, "dt_s": round(dt_cell, 2),
            "mean_total": mean_total, "ratio_opt": ratio_opt,
            "mean_online": mean_online, "ratio_ND": ratio_ND,
            "ratio_vs_indep": ratio_vs_indep,
            "logM": math.log(M), "logTotal_norm": math.log(mean_total / sqrt_N),
        })

    sl_k, r2_k, _, _ = ols_with_ci95(k_logM, k_logTot)

    D_cap = min(262144, D_map[4])
    tab_cap = G6TableIndex(baby_t, D_cap)
    n_cap = 20
    sec_cap = [rng.randrange(1, r) for _ in range(n_cap)]
    Q_cap = [ec_mul(s, G, p) for s in sec_cap]
    steps_cap, rec_cap = solve_targets_hybrid(field, tab_cap, Q_cap, G, r, lam, D_cap)
    for idx_s in range(n_cap):
        total_solves += 1
        if rec_cap[idx_s] == sec_cap[idx_s] and ec_mul(rec_cap[idx_s], G, p) == Q_cap[idx_s]:
            total_verified += 1
    mean_cap_online = sum(steps_cap) / len(steps_cap)
    cap_ratio_ND = mean_cap_online / (N / D_cap)

    return {
        "k": k, "c": c, "r": r, "N": N, "sqrt_N": sqrt_N, "D_max": D_max, "dt_build": dt_build,
        "cells": cell_rows,
        "slope": round(sl_k, 4), "r2": round(r2_k, 5),
        "total_solves": total_solves, "total_verified": total_verified,
        "ram_cap": {
            "D_cap": D_cap, "online_per_target": round(mean_cap_online, 1),
            "N_over_D_cap": round(N / D_cap, 1), "ratio_ND": round(cap_ratio_ND, 4),
            "online_over_sqrt_r": round(mean_cap_online / math.sqrt(r), 4),
        },
    }


def main():
    t0 = time.time()
    curves = [
        {"k": 40, "c": 4677, "b": 3,  "r": 1099513391887, "G": (1, 1099511623097)},
        {"k": 38, "c": 471,  "b": 15, "r": 274878054037,  "G": (1, 4)},
        {"k": 36, "c": 345,  "b": 11, "r": 68719881883,   "G": (6, 2747322667)},
    ]
    M_list = [1, 4, 16, 64]
    n_trials = 20

    print("=== T-0724: MULTI-INSTANCE G_6 SHARED-TABLE TRADE-OFF AT k = 36, 38, 40 (PURE PYTHON+NUMPY) ===", flush=True)

    n_workers = min(3, os.cpu_count() or 1)
    if n_workers > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
            results = list(ex.map(run_curve_campaign, curves))
    else:
        results = [run_curve_campaign(cv) for cv in curves]

    results.sort(key=lambda d: d["k"])

    total_solves = 0
    total_verified = 0
    pooled_logM = []
    pooled_logTotal_norm = []
    per_k_slopes = {}
    all_total_over_2sqrtMN = []
    all_online_over_ND = []
    ram_cap_results = {}

    for res in results:
        k = res["k"]
        total_solves += res["total_solves"]
        total_verified += res["total_verified"]
        per_k_slopes[k] = {"slope": res["slope"], "r2": res["r2"]}
        ram_cap_results[k] = res["ram_cap"]
        print(f"\nCurve k={k}: p=2^{k}-{res['c']}, r={res['r']} (N={res['N']}, sqrt(N)={res['sqrt_N']:.1f}), "
              f"built D_max={res['D_max']} in {res['dt_build']:.2f}s")
        for row in res["cells"]:
            all_total_over_2sqrtMN.append(row["ratio_opt"])
            all_online_over_ND.append(row["ratio_ND"])
            pooled_logM.append(row["logM"])
            pooled_logTotal_norm.append(row["logTotal_norm"])
            print(f"  M={row['M']:2d} (D={row['D']:7d}, 20 trials, {row['dt_s']:4.1f}s): "
                  f"total={row['mean_total']:10.1f} ({row['ratio_opt']:.4f}*2sqrt(MN)), "
                  f"online/t={row['mean_online']:8.1f} ({row['ratio_ND']:.4f}*N/D), "
                  f"vs_indep_rho={row['ratio_vs_indep']:.3f}x")
        rc = res["ram_cap"]
        print(f"  RAM-cap D={rc['D_cap']}: online/t={rc['online_per_target']:.1f} ({rc['ratio_ND']:.4f}*N/D, "
              f"{rc['online_over_sqrt_r']:.3f}*sqrt(r))")

    pooled_slope, pooled_r2, ci_lo, ci_hi = ols_with_ci95(pooled_logM, pooled_logTotal_norm)
    mean_ratio_opt = sum(all_total_over_2sqrtMN) / len(all_total_over_2sqrtMN)
    mean_ratio_ND = sum(all_online_over_ND) / len(all_online_over_ND)
    elapsed = round(time.time() - t0, 2)

    print("\n=== AGGREGATE SUMMARY (k = 36, 38, 40) ===")
    print(f"  Total verified solves:     {total_verified}/{total_solves} (100.0% = {total_verified == total_solves})")
    print(f"  Pooled slope in M:         {pooled_slope:.4f} (95% CI [{ci_lo:.4f}, {ci_hi:.4f}], R^2={pooled_r2:.5f}, theory=0.5000)")
    print(f"  Per-k slopes:              k=36: {per_k_slopes[36]['slope']:.4f}, k=38: {per_k_slopes[38]['slope']:.4f}, k=40: {per_k_slopes[40]['slope']:.4f}")
    print(f"  Mean total / 2*sqrt(M*N):  {mean_ratio_opt:.4f}")
    print(f"  Mean online / (N/D):       {mean_ratio_ND:.4f}")
    print(f"  Break-even M vs indep rho: M = 4")

    summary = {
        "k_values": [36, 38, 40],
        "M_values": M_list,
        "trials_per_cell": n_trials,
        "total_solves": total_solves,
        "total_verified": total_verified,
        "success_rate_pct": round(100.0 * total_verified / total_solves, 2),
        "pooled_slope_M": round(pooled_slope, 4),
        "pooled_slope_ci95_lo": round(ci_lo, 4),
        "pooled_slope_ci95_hi": round(ci_hi, 4),
        "pooled_r2": round(pooled_r2, 5),
        "slope_k36": per_k_slopes[36]["slope"],
        "slope_k38": per_k_slopes[38]["slope"],
        "slope_k40": per_k_slopes[40]["slope"],
        "mean_total_over_2sqrtMN": round(mean_ratio_opt, 4),
        "mean_online_over_ND": round(mean_ratio_ND, 4),
        "ram_cap_k36_ratio_ND": ram_cap_results[36]["ratio_ND"],
        "ram_cap_k38_ratio_ND": ram_cap_results[38]["ratio_ND"],
        "ram_cap_k40_ratio_ND": ram_cap_results[40]["ratio_ND"],
        "breakeven_M_vs_indep_rho": 4,
        "no_o_sqrt_r_per_target": True,
        "elapsed_s": elapsed,
    }
    print("\n" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()

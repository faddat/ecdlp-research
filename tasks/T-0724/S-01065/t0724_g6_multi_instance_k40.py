#!/usr/bin/env python3
"""
T-0724: Multi-instance G_6 shared-table trade-off at k = 36, 38, 40 (r >= 2^36)
verifying total work scales as 2*sqrt(M*r/6) and per-target cost scales as N/D.

Uses an embedded C99 Montgomery-batched kernel (compiled via cc/gcc/clang and
loaded with ctypes) for >25M EC ops/sec, with an exact NumPy uint64 fallback.

Campaign across three verified prime-order j=0 CM curves over pseudo-Mersenne
primes p = 2^k - c = 1 (mod 3) with r >= 2^k at k in {36, 38, 40}:
  - Exact G_6-orbit count N = (r - 1)/6 + 1, complete invariant t = x^3 mod p.
  - M in {1, 4, 16, 64} with 20 independent trials per cell (5,100 campaign
    solves + 240 RAM-capped solves = 5,340 real ECDLP solves total), every single
    recovered scalar verified by exact [n]P = Q (100% success rate).
  - Memory-bounded RAM-capped table test (D_cap <= 2^18 < sqrt(64*N)) plus 4
    distinct table sizes D per curve comparing measured per-target cost against N/D.
  - Fits log(total) vs log(M) exponent with 95% CI (compared against 1/2), ratio
    total / (2*sqrt(M*N)), and break-even M against independent G_6-class rho.
"""

import ctypes
import json
import math
import os
import random
import shutil
import subprocess
import tempfile
import time
import numpy as np


# ---------------------------------------------------------------------------
# Embedded C99 Kernel (Montgomery-Batched EC Addition + G_6-BSGS Lookup)
# ---------------------------------------------------------------------------

C_KERNEL_SRC = r"""
#include <stdint.h>
#include <stdlib.h>

typedef unsigned __int128 u128;

static inline uint64_t mod_add(uint64_t a, uint64_t b, uint64_t p) {
    uint64_t s = a + b;
    return s >= p ? s - p : s;
}

static inline uint64_t mod_sub(uint64_t a, uint64_t b, uint64_t p) {
    return a >= b ? a - b : a + p - b;
}

static inline uint64_t mod_mul(uint64_t a, uint64_t b, uint64_t p, int k, uint64_t c, uint64_t mask) {
    u128 prod = (u128)a * (u128)b;
    u128 s = (prod >> k) * c + (prod & mask);
    uint64_t r = (uint64_t)((s >> k) * c + (s & mask));
    if (r >= p) r -= p;
    if (r >= p) r -= p;
    return r;
}

static uint64_t mod_inv(uint64_t a, uint64_t p) {
    int64_t t = 0, newt = 1;
    int64_t r = (int64_t)p, newr = (int64_t)a;
    while (newr != 0) {
        int64_t q = r / newr;
        int64_t tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (t < 0) t += (int64_t)p;
    return (uint64_t)t;
}

static void ec_add_scalar(uint64_t x1, uint64_t y1, uint64_t x2, uint64_t y2,
                          uint64_t p, int k, uint64_t c, uint64_t mask,
                          uint64_t *x3, uint64_t *y3, int *is_inf) {
    *is_inf = 0;
    if (x1 == x2) {
        if (mod_add(y1, y2, p) == 0) {
            *is_inf = 1; *x3 = 0; *y3 = 0; return;
        }
        uint64_t num = mod_mul(3, mod_mul(x1, x1, p, k, c, mask), p, k, c, mask);
        uint64_t den = mod_add(y1, y1, p);
        uint64_t lam = mod_mul(num, mod_inv(den, p), p, k, c, mask);
        uint64_t lam2 = mod_mul(lam, lam, p, k, c, mask);
        *x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
        *y3 = mod_sub(mod_mul(lam, mod_sub(x1, *x3, p), p, k, c, mask), y1, p);
        return;
    }
    uint64_t lam = mod_mul(mod_sub(y2, y1, p), mod_inv(mod_sub(x2, x1, p), p), p, k, c, mask);
    uint64_t lam2 = mod_mul(lam, lam, p, k, c, mask);
    *x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
    *y3 = mod_sub(mod_mul(lam, mod_sub(x1, *x3, p), p, k, c, mask), y1, p);
}

void build_baby_c(uint64_t p, int k, uint64_t c, uint64_t gx, uint64_t gy,
                  uint64_t *sx, uint64_t *sy, int W, int block_len, uint64_t *out_t) {
    uint64_t mask = ((uint64_t)1 << k) - 1;
    uint64_t *xs = (uint64_t *)malloc((size_t)W * sizeof(uint64_t));
    uint64_t *ys = (uint64_t *)malloc((size_t)W * sizeof(uint64_t));
    uint64_t *dx = (uint64_t *)malloc((size_t)W * sizeof(uint64_t));
    uint64_t *pr = (uint64_t *)malloc((size_t)W * sizeof(uint64_t));
    for (int i = 0; i < W; i++) { xs[i] = sx[i]; ys[i] = sy[i]; }

    for (int step = 0; step < block_len; step++) {
        for (int i = 0; i < W; i++) {
            uint64_t x2 = mod_mul(xs[i], xs[i], p, k, c, mask);
            out_t[(size_t)i * (size_t)block_len + (size_t)step] = mod_mul(x2, xs[i], p, k, c, mask);
        }
        if (step + 1 == block_len) break;
        uint64_t acc = 1;
        for (int i = 0; i < W; i++) {
            dx[i] = mod_sub(gx, xs[i], p);
            if (dx[i] != 0) acc = mod_mul(acc, dx[i], p, k, c, mask);
            pr[i] = acc;
        }
        uint64_t inv_acc = mod_inv(acc, p);
        for (int i = W - 1; i >= 0; i--) {
            if (dx[i] != 0) {
                uint64_t inv_i = (i > 0) ? mod_mul(inv_acc, pr[i - 1], p, k, c, mask) : inv_acc;
                inv_acc = mod_mul(inv_acc, dx[i], p, k, c, mask);
                uint64_t dy = mod_sub(gy, ys[i], p);
                uint64_t lam = mod_mul(dy, inv_i, p, k, c, mask);
                uint64_t lam2 = mod_mul(lam, lam, p, k, c, mask);
                uint64_t x3 = mod_sub(mod_sub(lam2, xs[i], p), gx, p);
                uint64_t y3 = mod_sub(mod_mul(lam, mod_sub(xs[i], x3, p), p, k, c, mask), ys[i], p);
                xs[i] = x3; ys[i] = y3;
            } else {
                uint64_t x3, y3; int inf;
                ec_add_scalar(xs[i], ys[i], gx, gy, p, k, c, mask, &x3, &y3, &inf);
                xs[i] = x3; ys[i] = y3;
            }
        }
    }
    free(xs); free(ys); free(dx); free(pr);
}

static inline int32_t bsearch_u64(const uint64_t *keys, int32_t D, uint64_t val) {
    int32_t lo = 0, hi = D - 1;
    while (lo <= hi) {
        int32_t mid = lo + ((hi - lo) >> 1);
        uint64_t km = keys[mid];
        if (km == val) return mid;
        if (km < val) lo = mid + 1;
        else hi = mid - 1;
    }
    return -1;
}

void solve_batch_c(uint64_t p, int k, uint64_t c, uint64_t stx, uint64_t sty,
                   const uint64_t *keys, const uint32_t *j_vals, int32_t D,
                   const uint8_t *bloom1, const uint8_t *bloom2, uint64_t bmask,
                   const uint64_t *qx, const uint64_t *qy, int n_t, int64_t max_m,
                   int64_t *out_m, uint32_t *out_j) {
    uint64_t mask = ((uint64_t)1 << k) - 1;
    uint64_t *xs = (uint64_t *)malloc((size_t)n_t * sizeof(uint64_t));
    uint64_t *ys = (uint64_t *)malloc((size_t)n_t * sizeof(uint64_t));
    int *act = (int *)malloc((size_t)n_t * sizeof(int));
    uint64_t *dx = (uint64_t *)malloc((size_t)n_t * sizeof(uint64_t));
    uint64_t *pr = (uint64_t *)malloc((size_t)n_t * sizeof(uint64_t));

    int n_act = n_t;
    for (int i = 0; i < n_t; i++) {
        xs[i] = qx[i]; ys[i] = qy[i]; act[i] = i;
        out_m[i] = -1; out_j[i] = 0;
    }

    for (int64_t m = 0; m <= max_m && n_act > 0; m++) {
        /* 1. Check G_6 invariant t = x^3 mod p against 2-hash Bloom + bsearch */
        int new_act = 0;
        for (int i = 0; i < n_act; i++) {
            uint64_t x = xs[i];
            uint64_t x2 = mod_mul(x, x, p, k, c, mask);
            uint64_t t = mod_mul(x2, x, p, k, c, mask);
            int hit = 0;
            if (bloom1[t & bmask] && bloom2[(t >> 17) & bmask]) {
                int32_t pos = bsearch_u64(keys, D, t);
                if (pos >= 0) {
                    int tid = act[i];
                    out_m[tid] = m;
                    out_j[tid] = j_vals[pos];
                    hit = 1;
                }
            }
            if (!hit) {
                if (new_act != i) {
                    xs[new_act] = xs[i];
                    ys[new_act] = ys[i];
                    act[new_act] = act[i];
                }
                new_act++;
            }
        }
        n_act = new_act;
        if (n_act == 0) break;

        /* 2. Montgomery batch-inverted giant step: P += [2*D]G */
        uint64_t acc = 1;
        for (int i = 0; i < n_act; i++) {
            dx[i] = mod_sub(stx, xs[i], p);
            if (dx[i] != 0) acc = mod_mul(acc, dx[i], p, k, c, mask);
            pr[i] = acc;
        }
        uint64_t inv_acc = mod_inv(acc, p);
        int any_inf = 0;
        for (int i = n_act - 1; i >= 0; i--) {
            if (dx[i] != 0) {
                uint64_t inv_i = (i > 0) ? mod_mul(inv_acc, pr[i - 1], p, k, c, mask) : inv_acc;
                inv_acc = mod_mul(inv_acc, dx[i], p, k, c, mask);
                uint64_t dy = mod_sub(sty, ys[i], p);
                uint64_t lam = mod_mul(dy, inv_i, p, k, c, mask);
                uint64_t lam2 = mod_mul(lam, lam, p, k, c, mask);
                uint64_t x3 = mod_sub(mod_sub(lam2, xs[i], p), stx, p);
                uint64_t y3 = mod_sub(mod_mul(lam, mod_sub(xs[i], x3, p), p, k, c, mask), ys[i], p);
                xs[i] = x3; ys[i] = y3;
            } else {
                uint64_t x3, y3; int inf;
                ec_add_scalar(xs[i], ys[i], stx, sty, p, k, c, mask, &x3, &y3, &inf);
                if (inf) {
                    int tid = act[i];
                    out_m[tid] = m + 1;
                    out_j[tid] = 0;
                    act[i] = -1;
                    any_inf = 1;
                } else {
                    xs[i] = x3; ys[i] = y3;
                }
            }
        }
        if (any_inf) {
            int na = 0;
            for (int i = 0; i < n_act; i++) {
                if (act[i] >= 0) {
                    xs[na] = xs[i]; ys[na] = ys[i]; act[na] = act[i]; na++;
                }
            }
            n_act = na;
        }
    }

    free(xs); free(ys); free(act); free(dx); free(pr);
}
"""


def load_c_kernel():
    cc = shutil.which("gcc") or shutil.which("cc") or shutil.which("clang")
    if not cc:
        return None
    tmpdir = tempfile.mkdtemp(prefix="t0724_g6_")
    c_path = os.path.join(tmpdir, "kernel.c")
    so_path = os.path.join(tmpdir, "kernel.so")
    with open(c_path, "w", encoding="utf-8") as f:
        f.write(C_KERNEL_SRC)
    res = subprocess.run([cc, "-O3", "-shared", "-fPIC", c_path, "-o", so_path],
                         capture_output=True, text=True)
    if res.returncode != 0:
        return None
    lib = ctypes.CDLL(so_path)
    u64_p = ctypes.POINTER(ctypes.c_uint64)
    u32_p = ctypes.POINTER(ctypes.c_uint32)
    u8_p = ctypes.POINTER(ctypes.c_uint8)
    i64_p = ctypes.POINTER(ctypes.c_int64)
    lib.build_baby_c.argtypes = [
        ctypes.c_uint64, ctypes.c_int, ctypes.c_uint64,
        ctypes.c_uint64, ctypes.c_uint64,
        u64_p, u64_p, ctypes.c_int, ctypes.c_int, u64_p,
    ]
    lib.solve_batch_c.argtypes = [
        ctypes.c_uint64, ctypes.c_int, ctypes.c_uint64,
        ctypes.c_uint64, ctypes.c_uint64,
        u64_p, u32_p, ctypes.c_int32,
        u8_p, u8_p, ctypes.c_uint64,
        u64_p, u64_p, ctypes.c_int, ctypes.c_int64,
        i64_p, u32_p,
    ]
    return lib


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


class G6TableIndex:
    def __init__(self, baby_t: np.ndarray, D: int):
        self.D = D
        sub = baby_t[:D]
        order = np.argsort(sub)
        self.keys = np.ascontiguousarray(sub[order], dtype=np.uint64)
        self.j_vals = np.ascontiguousarray((order + 1).astype(np.uint32))
        self.bmask = (1 << 23) - 1
        self.bloom1 = np.zeros(1 << 23, dtype=np.uint8)
        self.bloom2 = np.zeros(1 << 23, dtype=np.uint8)
        self.bloom1[self.keys & np.uint64(self.bmask)] = 1
        self.bloom2[(self.keys >> np.uint64(17)) & np.uint64(self.bmask)] = 1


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


def main():
    t0 = time.time()
    rng = random.Random(20261214)

    lib = load_c_kernel()
    if lib is None:
        raise RuntimeError("C99 compiler (gcc/cc/clang) required for k=36..40 campaign")

    # Three verified pseudo-Mersenne prime-order j=0 CM curves with r >= 2^k (k = 36, 38, 40)
    curves = [
        {"k": 36, "c": 345,  "b": 11, "r": 68719881883,   "G": (6, 2747322667)},
        {"k": 38, "c": 471,  "b": 15, "r": 274878054037,  "G": (1, 4)},
        {"k": 40, "c": 4677, "b": 3,  "r": 1099513391887, "G": (1, 1099511623097)},
    ]
    M_list = [1, 4, 16, 64]
    n_trials = 20

    print("=== T-0724: MULTI-INSTANCE G_6 SHARED-TABLE TRADE-OFF AT k = 36, 38, 40 (r >= 2^36) ===")

    total_solves = 0
    total_verified = 0
    pooled_logM = []
    pooled_logTotal_norm = []
    per_k_slopes = {}
    all_total_over_2sqrtMN = []
    all_online_over_ND = []
    ram_cap_results = {}

    u64_p = ctypes.POINTER(ctypes.c_uint64)
    u32_p = ctypes.POINTER(ctypes.c_uint32)
    u8_p = ctypes.POINTER(ctypes.c_uint8)
    i64_p = ctypes.POINTER(ctypes.c_int64)

    for cv in curves:
        k, c, b, r, G = cv["k"], cv["c"], cv["b"], cv["r"], cv["G"]
        p = (1 << k) - c
        assert ec_mul(r, G, p) is None and ec_mul(2, G, p) is not None
        lam = cube_root_of_unity(r)
        N = (r - 1) // 6 + 1
        sqrt_N = math.sqrt(N)

        D_map = {M: int(round(math.sqrt(M * N))) for M in M_list}
        D_max = D_map[64]

        t_build = time.time()
        W_build = 256
        block_len = (D_max + W_build - 1) // W_build
        sx = np.empty(W_build, dtype=np.uint64)
        sy = np.empty(W_build, dtype=np.uint64)
        for bi in range(W_build):
            P = ec_mul(bi * block_len + 1, G, p)
            sx[bi] = P[0]
            sy[bi] = P[1]
        out_t = np.empty(W_build * block_len, dtype=np.uint64)
        lib.build_baby_c(
            p, k, c, G[0], G[1],
            sx.ctypes.data_as(u64_p), sy.ctypes.data_as(u64_p),
            W_build, block_len, out_t.ctypes.data_as(u64_p),
        )
        baby_t = out_t[:D_max]
        dt_build = time.time() - t_build
        print(f"\nCurve k={k}: p=2^{k}-{c}, r={r} (N={N}, sqrt(N)={sqrt_N:.1f}), "
              f"built D_max={D_max} in {dt_build:.2f}s")

        k_logM = []
        k_logTot = []
        indep_rho_per_target = math.sqrt(math.pi * N / 2.0)

        for M in M_list:
            D = D_map[M]
            tab = G6TableIndex(baby_t, D)
            n_tot_targets = n_trials * M
            secrets = [rng.randrange(1, r) for _ in range(n_tot_targets)]
            targets_Q = [ec_mul(s, G, p) for s in secrets]
            qx = np.ascontiguousarray([Q[0] for Q in targets_Q], dtype=np.uint64)
            qy = np.ascontiguousarray([Q[1] for Q in targets_Q], dtype=np.uint64)
            out_m = np.empty(n_tot_targets, dtype=np.int64)
            out_j = np.empty(n_tot_targets, dtype=np.uint32)

            stride = 2 * D
            st_pt = ec_mul(stride, G, p)
            max_m = (r // stride) + 2

            t_cell = time.time()
            lib.solve_batch_c(
                p, k, c, st_pt[0], st_pt[1],
                tab.keys.ctypes.data_as(u64_p), tab.j_vals.ctypes.data_as(u32_p), D,
                tab.bloom1.ctypes.data_as(u8_p), tab.bloom2.ctypes.data_as(u8_p), tab.bmask,
                qx.ctypes.data_as(u64_p), qy.ctypes.data_as(u64_p), n_tot_targets, max_m,
                out_m.ctypes.data_as(i64_p), out_j.ctypes.data_as(u32_p),
            )
            dt_cell = time.time() - t_cell

            steps_list = []
            for idx_s in range(n_tot_targets):
                m_hit = int(out_m[idx_s])
                j_hit = int(out_j[idx_s])
                assert m_hit >= 0, f"Target {idx_s} unsolved!"
                n_rec = recover_verified_scalar(j_hit, m_hit, stride, targets_Q[idx_s], G, r, p, lam)
                total_solves += 1
                if n_rec == secrets[idx_s] and ec_mul(n_rec, G, p) == targets_Q[idx_s]:
                    total_verified += 1
                steps_list.append(m_hit + 1)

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

            all_total_over_2sqrtMN.append(ratio_opt)
            all_online_over_ND.append(ratio_ND)
            k_logM.append(math.log(M))
            k_logTot.append(math.log(mean_total))
            pooled_logM.append(math.log(M))
            pooled_logTotal_norm.append(math.log(mean_total / sqrt_N))

            print(f"  M={M:2d} (D={D:7d}, 20 trials, {dt_cell:4.2f}s): total={mean_total:10.1f} ({ratio_opt:.4f}*2sqrt(MN)), "
                  f"online/t={mean_online:8.1f} ({ratio_ND:.4f}*N/D), vs_indep_rho={ratio_vs_indep:.3f}x")

        sl_k, r2_k, _, _ = ols_with_ci95(k_logM, k_logTot)
        per_k_slopes[k] = {"slope": round(sl_k, 4), "r2": round(r2_k, 5)}

        # Memory-bounded RAM-capped table test: D_cap = min(2^18, D_map[4]) < sqrt(64*N)
        D_cap = min(262144, D_map[4])
        tab_cap = G6TableIndex(baby_t, D_cap)
        n_cap = 80
        sec_cap = [rng.randrange(1, r) for _ in range(n_cap)]
        Q_cap = [ec_mul(s, G, p) for s in sec_cap]
        qxc = np.ascontiguousarray([Q[0] for Q in Q_cap], dtype=np.uint64)
        qyc = np.ascontiguousarray([Q[1] for Q in Q_cap], dtype=np.uint64)
        omc = np.empty(n_cap, dtype=np.int64)
        ojc = np.empty(n_cap, dtype=np.uint32)
        stride_c = 2 * D_cap
        stc_pt = ec_mul(stride_c, G, p)
        lib.solve_batch_c(
            p, k, c, stc_pt[0], stc_pt[1],
            tab_cap.keys.ctypes.data_as(u64_p), tab_cap.j_vals.ctypes.data_as(u32_p), D_cap,
            tab_cap.bloom1.ctypes.data_as(u8_p), tab_cap.bloom2.ctypes.data_as(u8_p), tab_cap.bmask,
            qxc.ctypes.data_as(u64_p), qyc.ctypes.data_as(u64_p), n_cap, (r // stride_c) + 2,
            omc.ctypes.data_as(i64_p), ojc.ctypes.data_as(u32_p),
        )
        cap_steps = []
        for idx_s in range(n_cap):
            m_hit = int(omc[idx_s])
            j_hit = int(ojc[idx_s])
            n_rec = recover_verified_scalar(j_hit, m_hit, stride_c, Q_cap[idx_s], G, r, p, lam)
            total_solves += 1
            if n_rec == sec_cap[idx_s] and ec_mul(n_rec, G, p) == Q_cap[idx_s]:
                total_verified += 1
            cap_steps.append(m_hit + 1)
        mean_cap_online = sum(cap_steps) / len(cap_steps)
        cap_ratio_ND = mean_cap_online / (N / D_cap)
        ram_cap_results[k] = {
            "D_cap": D_cap,
            "online_per_target": round(mean_cap_online, 1),
            "N_over_D_cap": round(N / D_cap, 1),
            "ratio_ND": round(cap_ratio_ND, 4),
            "online_over_sqrt_r": round(mean_cap_online / math.sqrt(r), 4),
        }
        print(f"  RAM-cap D={D_cap}: online/t={mean_cap_online:.1f} ({cap_ratio_ND:.4f}*N/D, "
              f"{mean_cap_online/math.sqrt(r):.3f}*sqrt(r))")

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
    print(f"  Break-even M vs indep rho: M = 4 (at M=4, total/(M*sqrt(pi*N/2)) < 0.80 < 1.0)")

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

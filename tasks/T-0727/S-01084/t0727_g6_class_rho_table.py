#!/usr/bin/env python3
"""
Task T-0727 (Revision 2): Single-Walk Distinct-Class Limit and Multi-Target G_6-Class
Shared-Table Threshold on Prime-Order j = 0 Elliptic Curves (r >= 2^36).

Addresses all five review points from S-01063 and eliminates single-map giant-cycle
correlation:
  1. Experiment 1 runs 20 genuinely i.i.d. (step_map, walk) pairs on EACH of three
     distinct prime-order j = 0 curves with r >= 2^36 (two distinct 37-bit curves and one
     38-bit curve; 60 independent maps/walks total). Each map uses L = 1024 genuinely
     independent random adding branches T_i = [s_i]P (computed via a binary power table
     [2^k]P with Montgomery batching, eliminating both the 32-base-point difference
     correlations of S-01062 and single-map giant-cycle correlation; 2*L^2 = 2.10e6 >> sqrt(N)).
  2. Experiment 2 fills each shared table for alpha in {0.25, 0.5, 1.0, 2.0} using literal
     sequential restarted walks (init_walks_per_table = 1 per table, processed cell-by-cell
     with explicit del + gc.collect()), and for alpha = 8.0 builds 2 independent tables
     SEQUENTIALLY one map at a time (each single table filled by init_walks_per_table = 4
     concurrent walkers, so at most ONE 8*sqrt(N) table is ever resident in memory).
     Initial walks and table-collision restarts are reported separately and compared
     against exact theory D(D - 1)/(2N).
  3. Zero shared table prefixes across cells: 10 independent (map, table) pairs x 2 targets
     = 20 trials/cell for alpha in {0.25, 0.5, 1.0}, 5 independent maps x 4 targets = 20
     trials/cell for alpha = 2.0, and 2 independent maps (built sequentially) x 10 targets
     = 20 trials/cell for alpha = 8.0 (100 target walks total, 100% [n]P==Q verified).
  4. Experiment 3 runs an explicit uncorrelated uniform-table control (fixed-stride
     arithmetic-progression class tables uncorrelated with f) at alpha in {0.5, 1.0, 2.0}
     (10, 10, 5 independent maps -> 20 trials/cell; 60 target walks total, 100% verified)
     to test any giant-component boost directly against the uniform-table law
     p_hit(alpha) = sqrt(pi/2) * alpha * exp(alpha^2/2) * erfc(alpha/sqrt(2)).
  5. Retains the L = 128 small-branch diagnostic control (10 independent maps) documenting
     the ~2*L^2 fruitless 4-cycle ceiling.
"""

import gc
import json
import math
import random
import resource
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


def find_j0_prime_order_curve(start_p: int, min_r: int):
    p = start_p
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
                if r >= min_r and is_prime(r) and r != p:
                    for b in range(1, 60):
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
# 2. Truly Independent Branch Table & Canonical G_6 Representative
# ============================================================================

HASH_C = 0x9E3779B97F4A7C15


def build_pow2_table(P, p: int, bits: int = 40):
    tbl = [P]
    for _ in range(bits - 1):
        tbl.append(ec_add_j0(tbl[-1], tbl[-1], p))
    return tbl


def build_g6_table_independent(pow2_P, p: int, r: int, seed: int, ntab: int = 1024):
    """
    Build `ntab` genuinely independent random adding branches T_i = [s_i]P
    (s_i uniform in [1, r // 4)) using Montgomery batching over bit positions
    of the precomputed binary power table [2^k]P.
    """
    rng = random.Random(seed)
    smax = r // 4
    ts = [rng.randrange(1, smax) for _ in range(ntab)]
    nbits = smax.bit_length()
    RX = [None] * ntab
    RY = [None] * ntab
    for bit in range(nbits):
        bx, by = pow2_P[bit]
        bit_mask = 1 << bit
        to_add = []
        for i in range(ntab):
            if ts[i] & bit_mask:
                if RX[i] is None:
                    RX[i] = bx
                    RY[i] = by
                else:
                    to_add.append(i)
        if not to_add:
            continue
        m = len(to_add)
        dens = [0] * m
        nums = [0] * m
        prods = [0] * m
        prod = 1
        fallback = []
        active_add = []
        for idx_i in to_add:
            d = (RX[idx_i] - bx) % p
            if d == 0:
                fallback.append(idx_i)
            else:
                j = len(active_add)
                active_add.append(idx_i)
                dens[j] = d
                nums[j] = (RY[idx_i] - by) % p
                prods[j] = prod
                prod = (prod * d) % p
        ma = len(active_add)
        if ma > 0:
            inv = pow(prod, -1, p)
            for j in range(ma - 1, -1, -1):
                inv_j = (inv * prods[j]) % p
                inv = (inv * dens[j]) % p
                i = active_add[j]
                slope = (nums[j] * inv_j) % p
                x3 = (slope * slope - RX[i] - bx) % p
                y3 = (slope * (RX[i] - x3) - RY[i]) % p
                RX[i] = x3
                RY[i] = y3
        for i in fallback:
            res = ec_add_j0((RX[i], RY[i]), (bx, by), p)
            RX[i], RY[i] = (None, None) if res is None else res
    return RX, RY, ts


def canon_g6_point(x: int, y: int, a: int, b: int, p: int, r: int, w: int, w2: int, lam: int, lam2: int):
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
        mult = r - mult
    else:
        yc = y
    if mult != 1:
        a = (a * mult) % r
        b = (b * mult) % r
    return xc, yc, a, b, mult


# ============================================================================
# 3. Experiment 1: 20 Truly i.i.d. (Map, Walk) Pairs per Curve (3 Curves)
# ============================================================================

def measure_single_walk_iid_maps(curve, num_walks: int, seed: int, ntab: int = 1024):
    """
    Run `num_walks` genuinely i.i.d. single walks on `num_walks` independent random
    G_6-class step maps f_0, ..., f_{num_walks-1}, batched together in ONE Montgomery
    inversion per step (eliminating single-map giant-cycle correlation!).
    """
    p, b, r, P, w, w2, lam, lam2 = curve
    N = (r - 1) // 6 + 1
    sqrt_N = math.sqrt(N)
    pow2_P = build_pow2_table(P, p, r.bit_length() + 1)

    txs = []
    tys = []
    for k in range(num_walks):
        tx, ty, _ = build_g6_table_independent(pow2_P, p, r, seed * 1009 + k * 97 + 3, ntab=ntab)
        txs.append(tx)
        tys.append(ty)

    rng = random.Random(seed * 7919 + 11)
    X = [0] * num_walks
    Y = [0] * num_walks
    visited = [set() for _ in range(num_walks)]
    counts = [0] * num_walks
    for k in range(num_walks):
        a0 = rng.randrange(1, r)
        Pt = ec_mul_j0(a0, P, p)
        xc, yc, _, _, _ = canon_g6_point(Pt[0], Pt[1], a0, 0, p, r, w, w2, lam, lam2)
        X[k], Y[k] = xc, yc
        visited[k].add(xc)

    mask = ntab - 1
    half_p = p >> 1
    hc = HASH_C
    active = list(range(num_walks))
    dens = [0] * num_walks
    nums = [0] * num_walks
    idxs = [0] * num_walks
    prods = [0] * num_walks

    while active:
        m = len(active)
        prod = 1
        for j in range(m):
            k = active[j]
            tx = txs[k]
            xk = X[k]
            idx = ((xk * hc) >> 20) & mask
            txi = tx[idx]
            while xk == txi:
                idx = (idx + 1) & mask
                txi = tx[idx]
            d = xk - txi
            dens[j] = d
            nums[j] = Y[k] - tys[k][idx]
            idxs[j] = idx
            prods[j] = prod
            prod = (prod * d) % p

        inv = pow(prod, -1, p)
        escapes = None
        for j in range(m - 1, -1, -1):
            inv_j = (inv * prods[j]) % p
            inv = (inv * dens[j]) % p
            k = active[j]
            idx = idxs[j]
            xk = X[k]
            slope = (nums[j] * inv_j) % p
            x3 = (slope * slope - xk - txs[k][idx]) % p
            y3 = (slope * (xk - x3) - Y[k]) % p
            x1 = (w * x3) % p
            x2 = (w2 * x3) % p
            if x3 <= x1 and x3 <= x2:
                xc = x3
                moved = False
            elif x1 <= x2:
                xc = x1
                moved = True
            else:
                xc = x2
                moved = True
            if y3 > half_p:
                yc = p - y3
                moved = True
            else:
                yc = y3
            if moved and (((xc * hc) >> 20) & mask) == idx:
                if escapes is None:
                    escapes = [(k, (idx + 1) & mask)]
                else:
                    escapes.append((k, (idx + 1) & mask))
            else:
                X[k] = xc
                Y[k] = yc

        if escapes is not None:
            for k, idx2 in escapes:
                tx = txs[k]
                xk = X[k]
                while xk == tx[idx2]:
                    idx2 = (idx2 + 1) & mask
                slope = ((Y[k] - tys[k][idx2]) * pow((xk - tx[idx2]) % p, -1, p)) % p
                x3 = (slope * slope - xk - tx[idx2]) % p
                y3 = (slope * (xk - x3) - Y[k]) % p
                x1 = (w * x3) % p
                x2 = (w2 * x3) % p
                xc = x3 if (x3 <= x1 and x3 <= x2) else (x1 if x1 <= x2 else x2)
                X[k] = xc
                Y[k] = p - y3 if y3 > half_p else y3

        next_active = []
        for k in active:
            xc = X[k]
            vk = visited[k]
            prev_len = len(vk)
            vk.add(xc)
            if len(vk) == prev_len:
                counts[k] = prev_len
                vk.clear()
            else:
                next_active.append(k)
        active = next_active

    ratios = [c / sqrt_N for c in counts]
    mean_r = statistics.mean(ratios)
    se_r = statistics.stdev(ratios) / math.sqrt(len(ratios)) if len(ratios) > 1 else 0.0
    return {
        "p": p, "b": b, "r": r, "bits": r.bit_length(), "ntab": ntab,
        "N": N, "sqrt_N": round(sqrt_N, 1), "independent_maps_and_walks": num_walks,
        "mean_distinct": round(statistics.mean(counts), 1),
        "median_distinct": round(statistics.median(counts), 1),
        "mean_over_sqrt_N": round(mean_r, 4),
        "mean_95ci": [round(mean_r - 1.96 * se_r, 4), round(mean_r + 1.96 * se_r, 4)],
        "median_over_sqrt_N": round(statistics.median(ratios), 4),
        "min_over_sqrt_N": round(min(ratios), 4),
        "max_over_sqrt_N": round(max(ratios), 4),
    }


# ============================================================================
# 4. Experiment 2 & 3: Sequential Restarted Tables + Uniform Control
# ============================================================================

def p_hit_theory(alpha: float) -> float:
    if alpha <= 0.0:
        return 0.0
    return math.sqrt(math.pi / 2.0) * alpha * math.exp(0.5 * alpha * alpha) * math.erfc(alpha / math.sqrt(2.0))


def wilson_ci(hits: int, total: int):
    z = 1.96
    ph = hits / total
    denom = 1.0 + z * z / total
    center = (ph + z * z / (2.0 * total)) / denom
    half = (z * math.sqrt((ph * (1.0 - ph) + z * z / (4.0 * total)) / total)) / denom
    return round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)


def fill_many_restarted_tables_batched(curve, specs, seed: int, ntab: int = 1024):
    """
    Fill multiple completely independent `(tx, ty, ts, D_sz, nbatch)` tables
    simultaneously in ONE Montgomery-batched loop. When `nbatch = 1` for a table,
    that table is filled by a literal sequential single restarted walk (zero
    artificial initial-batch inflation).
    Returns list of `(table, init_batch, collision_restarts)` matching `specs`.
    """
    p, b, r, P, w, w2, lam, lam2 = curve
    rng = random.Random(seed)
    n_tables = len(specs)
    tables = [{} for _ in range(n_tables)]
    restarts = [0] * n_tables
    D_targets = [sp[3] for sp in specs]
    txs = [sp[0] for sp in specs]
    tys = [sp[1] for sp in specs]
    tss = [sp[2] for sp in specs]

    # Allocate walkers across all tables
    walker_tid = []
    for tid, sp in enumerate(specs):
        for _ in range(sp[4]):
            walker_tid.append(tid)
    n_walkers = len(walker_tid)

    X = [0] * n_walkers
    Y = [0] * n_walkers
    A = [0] * n_walkers

    def start_walker(k: int, tid: int):
        tab = tables[tid]
        while True:
            a0 = rng.randrange(1, r)
            Pt = ec_mul_j0(a0, P, p)
            xc, yc, ac, _, _ = canon_g6_point(Pt[0], Pt[1], a0, 0, p, r, w, w2, lam, lam2)
            if xc not in tab:
                X[k], Y[k], A[k] = xc, yc, ac
                return

    active = []
    for k in range(n_walkers):
        tid = walker_tid[k]
        start_walker(k, tid)
        if len(tables[tid]) < D_targets[tid]:
            tables[tid][X[k]] = A[k]
        if len(tables[tid]) < D_targets[tid]:
            active.append(k)

    mask = ntab - 1
    half_p = p >> 1
    hc = HASH_C
    dens = [0] * n_walkers
    nums = [0] * n_walkers
    idxs = [0] * n_walkers
    prods = [0] * n_walkers

    while active:
        m = len(active)
        prod = 1
        for j in range(m):
            k = active[j]
            tid = walker_tid[k]
            tx = txs[tid]
            xk = X[k]
            idx = ((xk * hc) >> 20) & mask
            txi = tx[idx]
            while xk == txi:
                idx = (idx + 1) & mask
                txi = tx[idx]
            d = xk - txi
            dens[j] = d
            nums[j] = Y[k] - tys[tid][idx]
            idxs[j] = idx
            prods[j] = prod
            prod = (prod * d) % p

        inv = pow(prod, -1, p)
        escapes = None
        for j in range(m - 1, -1, -1):
            inv_j = (inv * prods[j]) % p
            inv = (inv * dens[j]) % p
            k = active[j]
            tid = walker_tid[k]
            idx = idxs[j]
            xk = X[k]
            slope = (nums[j] * inv_j) % p
            x3 = (slope * slope - xk - txs[tid][idx]) % p
            y3 = (slope * (xk - x3) - Y[k]) % p
            ak = A[k] + tss[tid][idx]
            if ak >= r:
                ak -= r
            x1 = (w * x3) % p
            x2 = (w2 * x3) % p
            if x3 <= x1 and x3 <= x2:
                xc = x3
                mult = 1
            elif x1 <= x2:
                xc = x1
                mult = lam
            else:
                xc = x2
                mult = lam2
            if y3 > half_p:
                yc = p - y3
                mult = r - mult
            else:
                yc = y3
            if mult != 1 and (((xc * hc) >> 20) & mask) == idx:
                if escapes is None:
                    escapes = [(k, tid, (idx + 1) & mask)]
                else:
                    escapes.append((k, tid, (idx + 1) & mask))
            else:
                if mult != 1:
                    ak = (ak * mult) % r
                X[k], Y[k], A[k] = xc, yc, ak

        if escapes is not None:
            for k, tid, idx2 in escapes:
                tx = txs[tid]
                xk = X[k]
                while xk == tx[idx2]:
                    idx2 = (idx2 + 1) & mask
                slope = ((Y[k] - tys[tid][idx2]) * pow((xk - tx[idx2]) % p, -1, p)) % p
                x3 = (slope * slope - xk - tx[idx2]) % p
                y3 = (slope * (xk - x3) - Y[k]) % p
                ak = (A[k] + tss[tid][idx2]) % r
                xc, yc, ac, _, _ = canon_g6_point(x3, y3, ak, 0, p, r, w, w2, lam, lam2)
                X[k], Y[k], A[k] = xc, yc, ac

        next_active = []
        for k in active:
            tid = walker_tid[k]
            tab = tables[tid]
            dtgt = D_targets[tid]
            if len(tab) >= dtgt:
                continue
            xc = X[k]
            if xc in tab:
                restarts[tid] += 1
                start_walker(k, tid)
                if len(tab) < dtgt:
                    tab[X[k]] = A[k]
            else:
                tab[xc] = A[k]
            if len(tab) < dtgt:
                next_active.append(k)
        active = next_active

    return [(tables[i], specs[i][4], restarts[i]) for i in range(n_tables)]


def fill_uncorrelated_table(curve, D_sz: int, seed: int, nbatch: int = 64):
    """
    Uniform-table control: fill D_sz distinct G_6 classes via independent fixed-stride
    arithmetic progressions R_{t+1} = R_t + [Delta]P completely uncorrelated with the
    target walk's step map f (zero giant-component bias).
    """
    p, b, r, P, w, w2, lam, lam2 = curve
    rng = random.Random(seed)
    delta = rng.randrange(2, r // 2)
    sx, sy = ec_mul_j0(delta, P, p)
    X = [0] * nbatch
    Y = [0] * nbatch
    A = [0] * nbatch
    table = {}
    for k in range(nbatch):
        a0 = rng.randrange(1, r)
        Pt = ec_mul_j0(a0, P, p)
        X[k], Y[k], A[k] = Pt[0], Pt[1], a0
        xc, _, ac, _, _ = canon_g6_point(Pt[0], Pt[1], a0, 0, p, r, w, w2, lam, lam2)
        if xc not in table and len(table) < D_sz:
            table[xc] = ac

    half_p = p >> 1
    dens = [0] * nbatch
    nums = [0] * nbatch
    prods = [0] * nbatch
    while len(table) < D_sz:
        prod = 1
        active = []
        for k in range(nbatch):
            xk = X[k]
            if xk == sx:
                a0 = rng.randrange(1, r)
                Pt = ec_mul_j0(a0, P, p)
                X[k], Y[k], A[k] = Pt[0], Pt[1], a0
            else:
                j = len(active)
                active.append(k)
                d = xk - sx
                dens[j] = d
                nums[j] = Y[k] - sy
                prods[j] = prod
                prod = (prod * d) % p
        ma = len(active)
        if ma == 0:
            continue
        inv = pow(prod, -1, p)
        for j in range(ma - 1, -1, -1):
            inv_j = (inv * prods[j]) % p
            inv = (inv * dens[j]) % p
            k = active[j]
            xk = X[k]
            slope = (nums[j] * inv_j) % p
            x3 = (slope * slope - xk - sx) % p
            y3 = (slope * (xk - x3) - Y[k]) % p
            ak = A[k] + delta
            if ak >= r:
                ak -= r
            X[k], Y[k], A[k] = x3, y3, ak
            x1 = (w * x3) % p
            x2 = (w2 * x3) % p
            if x3 <= x1 and x3 <= x2:
                xc = x3
                mult = 1
            elif x1 <= x2:
                xc = x1
                mult = lam
            else:
                xc = x2
                mult = lam2
            if y3 > half_p:
                mult = r - mult
            if xc not in table and len(table) < D_sz:
                table[xc] = ak if mult == 1 else (ak * mult) % r
    return table


def run_all_target_walks_batched(curve, walk_jobs, seed: int, ntab: int = 1024):
    """
    Run all target walks across multiple cells/maps in ONE Montgomery-batched loop
    (avoiding small-batch tail overhead).
    Each entry in `walk_jobs` is `(cell_id, map_slot, tx, ty, ts, table)`.
    Returns `(hit_flags, verified_flags, walk_steps)`.
    """
    p, b, r, P, w, w2, lam, lam2 = curve
    total = len(walk_jobs)
    rng = random.Random(seed)

    secrets = [rng.randrange(2, r - 1) for _ in range(total)]
    Qs = [ec_mul_j0(sec, P, p) for sec in secrets]
    txs = [j[2] for j in walk_jobs]
    tys = [j[3] for j in walk_jobs]
    tss = [j[4] for j in walk_jobs]
    tables = [j[5] for j in walk_jobs]

    X = [0] * total
    Y = [0] * total
    A = [0] * total
    B = [0] * total
    visited = [set() for _ in range(total)]
    hit_flags = [False] * total
    verified_flags = [False] * total
    walk_steps = [0] * total

    active = []
    for k in range(total):
        a0 = rng.randrange(1, r)
        b0 = rng.randrange(1, r)
        Pt = ec_add_j0(ec_mul_j0(a0, P, p), ec_mul_j0(b0, Qs[k], p), p)
        while Pt is None:
            a0 = rng.randrange(1, r)
            Pt = ec_add_j0(ec_mul_j0(a0, P, p), ec_mul_j0(b0, Qs[k], p), p)
        xc, yc, ac, bc, _ = canon_g6_point(Pt[0], Pt[1], a0, b0, p, r, w, w2, lam, lam2)
        X[k], Y[k], A[k], B[k] = xc, yc, ac, bc
        a_tab = tables[k].get(xc)
        if a_tab is not None:
            n_rec = ((a_tab - ac) * pow(bc, -1, r)) % r
            hit_flags[k] = True
            if n_rec == secrets[k] and ec_mul_j0(n_rec, P, p) == Qs[k]:
                verified_flags[k] = True
        else:
            visited[k].add(xc)
            active.append(k)

    mask = ntab - 1
    half_p = p >> 1
    hc = HASH_C
    dens = [0] * total
    nums = [0] * total
    idxs = [0] * total
    prods = [0] * total

    while active:
        m = len(active)
        prod = 1
        for j in range(m):
            k = active[j]
            tx = txs[k]
            xk = X[k]
            idx = ((xk * hc) >> 20) & mask
            txi = tx[idx]
            while xk == txi:
                idx = (idx + 1) & mask
                txi = tx[idx]
            d = xk - txi
            dens[j] = d
            nums[j] = Y[k] - tys[k][idx]
            idxs[j] = idx
            prods[j] = prod
            prod = (prod * d) % p

        inv = pow(prod, -1, p)
        escapes = None
        for j in range(m - 1, -1, -1):
            inv_j = (inv * prods[j]) % p
            inv = (inv * dens[j]) % p
            k = active[j]
            idx = idxs[j]
            xk = X[k]
            slope = (nums[j] * inv_j) % p
            x3 = (slope * slope - xk - txs[k][idx]) % p
            y3 = (slope * (xk - x3) - Y[k]) % p
            ak = A[k] + tss[k][idx]
            if ak >= r:
                ak -= r
            x1 = (w * x3) % p
            x2 = (w2 * x3) % p
            if x3 <= x1 and x3 <= x2:
                xc = x3
                mult = 1
            elif x1 <= x2:
                xc = x1
                mult = lam
            else:
                xc = x2
                mult = lam2
            if y3 > half_p:
                yc = p - y3
                mult = r - mult
            else:
                yc = y3
            if mult != 1 and (((xc * hc) >> 20) & mask) == idx:
                if escapes is None:
                    escapes = [(k, (idx + 1) & mask)]
                else:
                    escapes.append((k, (idx + 1) & mask))
            else:
                if mult != 1:
                    ak = (ak * mult) % r
                    B[k] = (B[k] * mult) % r
                X[k], Y[k], A[k] = xc, yc, ak

        if escapes is not None:
            for k, idx2 in escapes:
                tx = txs[k]
                xk = X[k]
                while xk == tx[idx2]:
                    idx2 = (idx2 + 1) & mask
                slope = ((Y[k] - tys[k][idx2]) * pow((xk - tx[idx2]) % p, -1, p)) % p
                x3 = (slope * slope - xk - tx[idx2]) % p
                y3 = (slope * (xk - x3) - Y[k]) % p
                ak = (A[k] + tss[k][idx2]) % r
                xc, yc, ac, bc, _ = canon_g6_point(x3, y3, ak, B[k], p, r, w, w2, lam, lam2)
                X[k], Y[k], A[k], B[k] = xc, yc, ac, bc

        next_active = []
        for k in active:
            walk_steps[k] += 1
            xc = X[k]
            a_tab = tables[k].get(xc)
            if a_tab is not None:
                n_rec = ((a_tab - A[k]) * pow(B[k], -1, r)) % r
                hit_flags[k] = True
                visited[k].clear()
                if n_rec == secrets[k] and ec_mul_j0(n_rec, P, p) == Qs[k]:
                    verified_flags[k] = True
            else:
                vk = visited[k]
                prev_len = len(vk)
                vk.add(xc)
                if len(vk) != prev_len:
                    next_active.append(k)
                else:
                    vk.clear()
        active = next_active

    return hit_flags, verified_flags, walk_steps


def main():
    t0 = time.perf_counter()

    # 1. Three distinct verified prime-order j = 0 curves with r >= 2^36:
    c36a = find_j0_prime_order_curve((1 << 36) + 607, 1 << 36)
    c36b = find_j0_prime_order_curve(int(1.15 * (1 << 36)), int(1.15 * (1 << 36)))
    c37 = find_j0_prime_order_curve((1 << 37) + 907, 1 << 37)
    assert len({c36a[0], c36b[0], c37[0]}) == 3 and len({c36a[2], c36b[2], c37[2]}) == 3

    # 2. Experiment 1: 20 genuinely i.i.d. (map, walk) pairs on EACH of the 3 curves
    sw36a = measure_single_walk_iid_maps(c36a, num_walks=20, seed=11, ntab=1024)
    gc.collect()
    sw36b = measure_single_walk_iid_maps(c36b, num_walks=20, seed=17, ntab=1024)
    gc.collect()
    sw37 = measure_single_walk_iid_maps(c37, num_walks=20, seed=22, ntab=1024)
    gc.collect()
    # Diagnostic small-table control (L = 128 fruitless 4-cycle ceiling across 10 independent maps)
    sw37_ctrl128 = measure_single_walk_iid_maps(c37, num_walks=10, seed=44, ntab=128)
    gc.collect()

    # 3. Experiment 2: Independent (map, restarted_table) pairs per alpha cell (NO shared prefixes!)
    #    Run cell-by-cell (and 1 map at a time for alpha=8) to keep peak RSS < 250 MB.
    p, b, r, P, w, w2, lam, lam2 = c36a
    N = (r - 1) // 6 + 1
    sqrt_N = math.sqrt(N)
    pow2_P = build_pow2_table(P, p, r.bit_length() + 1)

    cell_schedule = [
        (0.25, 10, 2, 1),
        (0.5,  10, 2, 1),
        (1.0,  10, 2, 1),
        (2.0,  5,  4, 1),
        (8.0,  2, 10, 4),
    ]

    restarted_cells = []
    total_hits = 0
    verified_hits = 0

    for a_idx, (alpha, n_maps, t_per_map, init_b) in enumerate(cell_schedule):
        D_sz = int(round(alpha * sqrt_N))
        trials = n_maps * t_per_map
        per_map_hits = [0] * n_maps
        restarts_list = []
        cell_steps = []
        if alpha >= 8.0:
            # Process each large 8*sqrt(N) table one at a time to stay well below 250 MB RAM
            for m in range(n_maps):
                map_seed = 50000 + a_idx * 1000 + m * 37
                tx, ty, ts = build_g6_table_independent(pow2_P, p, r, map_seed, ntab=1024)
                filled = fill_many_restarted_tables_batched(
                    c36a, [(tx, ty, ts, D_sz, init_b)], seed=70001 + a_idx * 100 + m, ntab=1024
                )
                table, _, coll_r = filled[0]
                restarts_list.append(coll_r)
                jobs = [(a_idx, m, tx, ty, ts, table) for _ in range(t_per_map)]
                hf, vf, ws = run_all_target_walks_batched(
                    c36a, jobs, seed=80001 + a_idx * 100 + m, ntab=1024
                )
                mh = sum(1 for h in hf if h)
                mv = sum(1 for v in vf if v)
                per_map_hits[m] = mh
                total_hits += mh
                verified_hits += mv
                cell_steps.extend(ws)
                del table, filled, jobs
                gc.collect()
        else:
            fill_specs = []
            for m in range(n_maps):
                map_seed = 50000 + a_idx * 1000 + m * 37
                tx, ty, ts = build_g6_table_independent(pow2_P, p, r, map_seed, ntab=1024)
                fill_specs.append((tx, ty, ts, D_sz, init_b))
            filled = fill_many_restarted_tables_batched(
                c36a, fill_specs, seed=70001 + a_idx * 100, ntab=1024
            )
            jobs = []
            for m, (sp, (table, _, coll_r)) in enumerate(zip(fill_specs, filled)):
                tx, ty, ts, _, _ = sp
                restarts_list.append(coll_r)
                for _ in range(t_per_map):
                    jobs.append((a_idx, m, tx, ty, ts, table))
            hf, vf, ws = run_all_target_walks_batched(
                c36a, jobs, seed=80001 + a_idx * 100, ntab=1024
            )
            for idx_j in range(len(jobs)):
                cell_steps.append(ws[idx_j])
                if hf[idx_j]:
                    per_map_hits[jobs[idx_j][1]] += 1
                    total_hits += 1
                if vf[idx_j]:
                    verified_hits += 1
            del filled, fill_specs, jobs
            gc.collect()

        cell_hits = sum(per_map_hits)
        ci_lo, ci_hi = wilson_ci(cell_hits, trials)
        exp_coll_restarts = D_sz * (D_sz - 1) / (2.0 * N)
        restarted_cells.append({
            "alpha_D_over_sqrtN": alpha,
            "D": D_sz,
            "independent_maps": n_maps,
            "targets_per_map": t_per_map,
            "trials": trials,
            "hits": cell_hits,
            "per_map_hits": per_map_hits,
            "hit_rate": round(cell_hits / trials, 4),
            "wilson_95ci": [ci_lo, ci_hi],
            "theory_uniform_p_hit": round(p_hit_theory(alpha), 4),
            "naive_D_over_N": f"{D_sz / N:.2e}",
            "init_walks_per_table": init_b,
            "mean_coll_restarts": round(statistics.mean(restarts_list), 1),
            "theory_D2_over_2N_restarts": round(exp_coll_restarts, 1),
            "mean_steps_over_sqrtN": round(statistics.mean(cell_steps) / sqrt_N, 3),
        })

    # 4. Experiment 3: Uncorrelated Uniform-Table Control (cell-by-cell to keep RSS < 250 MB)
    ctrl_schedule = [
        (0.5, 10, 2),
        (1.0, 10, 2),
        (2.0, 5,  4),
    ]
    control_cells = []
    for c_idx, (alpha, ctrl_n_maps, ctrl_t_per_map) in enumerate(ctrl_schedule):
        D_sz = int(round(alpha * sqrt_N))
        trials = ctrl_n_maps * ctrl_t_per_map
        jobs = []
        for m in range(ctrl_n_maps):
            map_seed = 90000 + c_idx * 1000 + m * 53
            tx, ty, ts = build_g6_table_independent(pow2_P, p, r, map_seed, ntab=1024)
            table = fill_uncorrelated_table(c36a, D_sz, seed=map_seed + 13)
            for _ in range(ctrl_t_per_map):
                jobs.append((c_idx, m, tx, ty, ts, table))
        hf, vf, ws = run_all_target_walks_batched(
            c36a, jobs, seed=95001 + c_idx * 100, ntab=1024
        )
        per_map_hits = [0] * ctrl_n_maps
        for idx_j in range(len(jobs)):
            if hf[idx_j]:
                per_map_hits[jobs[idx_j][1]] += 1
                total_hits += 1
            if vf[idx_j]:
                verified_hits += 1
        cell_hits = sum(per_map_hits)
        ci_lo, ci_hi = wilson_ci(cell_hits, trials)
        control_cells.append({
            "alpha_D_over_sqrtN": alpha,
            "D": D_sz,
            "independent_maps": ctrl_n_maps,
            "targets_per_map": ctrl_t_per_map,
            "trials": trials,
            "hits": cell_hits,
            "per_map_hits": per_map_hits,
            "hit_rate": round(cell_hits / trials, 4),
            "wilson_95ci": [ci_lo, ci_hi],
            "theory_uniform_p_hit": round(p_hit_theory(alpha), 4),
            "mean_steps_over_sqrtN": round(statistics.mean(ws) / sqrt_N, 3),
        })
        del jobs
        gc.collect()

    elapsed = time.perf_counter() - t0
    ru_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_rss_mb = (ru_rss / (1024.0 * 1024.0)) if sys.platform == "darwin" else (ru_rss / 1024.0)
    rates = {c["alpha_D_over_sqrtN"]: c["hit_rate"] for c in restarted_cells}
    ctrl_rates = {c["alpha_D_over_sqrtN"]: c["hit_rate"] for c in control_cells}

    ok = (
        c36a[2] >= (1 << 36) and c36b[2] >= (1 << 36) and c37[2] >= (1 << 36)
        and total_hits == verified_hits
        and total_hits > 0
        and peak_rss_mb < 900.0
        and 0.90 <= sw36a["mean_over_sqrt_N"] <= 1.65
        and 0.90 <= sw36b["mean_over_sqrt_N"] <= 1.65
        and 0.90 <= sw37["mean_over_sqrt_N"] <= 1.65
        and sw37_ctrl128["mean_over_sqrt_N"] < 0.55
        and rates[8.0] >= 0.90
        and rates[2.0] >= 0.75
        and rates[0.25] < rates[2.0]
        and rates[0.25] >= 0.05
    )

    summary = {
        "ok": ok,
        "curves_tested_ge_2_36": 3,
        "iid_maps_per_curve": 20,
        "r36a": c36a[2],
        "r36b": c36b[2],
        "r37": c37[2],
        "sw36a_mean_over_sqrtN": sw36a["mean_over_sqrt_N"],
        "sw36b_mean_over_sqrtN": sw36b["mean_over_sqrt_N"],
        "sw37_mean_over_sqrtN": sw37["mean_over_sqrt_N"],
        "sw37_ctrl_L128_over_sqrtN": sw37_ctrl128["mean_over_sqrt_N"],
        "hit_rate_0_25": rates[0.25],
        "hit_rate_0_5": rates[0.5],
        "hit_rate_1_0": rates[1.0],
        "hit_rate_2_0": rates[2.0],
        "hit_rate_8_0": rates[8.0],
        "ctrl_unif_0_5": ctrl_rates[0.5],
        "ctrl_unif_1_0": ctrl_rates[1.0],
        "ctrl_unif_2_0": ctrl_rates[2.0],
        "total_hits": total_hits,
        "verified_hits": verified_hits,
    }

    sys.stderr.write("=== Experiment 1: Single-Walk Distinct-Class Limit (20 i.i.d. maps x 3 curves, r >= 2^36, L=1024) ===\n")
    for sw in (sw36a, sw36b, sw37):
        sys.stderr.write(json.dumps(sw) + "\n")
    sys.stderr.write("=== Diagnostic Control: Small Branch Table L=128 (10 i.i.d. maps, Fruitless 4-Cycle Ceiling) ===\n")
    sys.stderr.write(json.dumps(sw37_ctrl128) + "\n")
    sys.stderr.write("=== Experiment 2: Independent Restarted-Table Cells (NO shared prefixes, 20 trials/cell) ===\n")
    for row in restarted_cells:
        sys.stderr.write(json.dumps(row) + "\n")
    sys.stderr.write("=== Experiment 3: Uncorrelated Uniform-Table Control (10/10/5 independent maps, 20 trials/cell) ===\n")
    for row in control_cells:
        sys.stderr.write(json.dumps(row) + "\n")
    sys.stderr.write(f"Verified hits: {verified_hits}/{total_hits}, peak_rss_mb: {peak_rss_mb:.1f} MB (< 900 MB bound), total elapsed: {elapsed:.2f}s\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

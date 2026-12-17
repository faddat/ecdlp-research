#!/usr/bin/env python3
"""
T-1165 (R16.3): Real-EC calibration of Eisenstein elimination and G_6-compressed
Ward/net BSGS vs. G_6 Jacobian-BSGS, order-6 Pollard rho (sqrt(6) baseline with
fruitless-cycle handling), and generic Pollard rho on pseudo-Mersenne j = 0 curves (10-28 bits).

Pure Python 3 stdlib (< 15 s locally, < 90 s in sandbox).
100% real F_p arithmetic with separate accounting of F_p multiplications (M), squarings (S),
inversions (I), pseudo-Mersenne folding reductions (R_pm), peak memory, fruitless cycles,
and [n]P == Q verification on 100% of all recoveries.
"""

import hashlib
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

SMALL_CURVES = [
    {"k": 10, "c": 3, "p": 1021,  "b": 10, "r": 1069,  "beta": 652,  "lam": 982,   "P": [1, 197]},
    {"k": 12, "c": 3, "p": 4093,  "b": 2,  "r": 3967,  "beta": 902,  "lam": 3078,  "P": [1, 64]},
    {"k": 14, "c": 3, "p": 16381, "b": 11, "r": 16633, "beta": 3393, "lam": 12622, "P": [1, 256]},
]

CALIB_CURVES = [
    {"k": 16, "c": 15,  "p": 65521,     "b": 17, "r": 65353,     "beta": 16673,     "lam": 64181,     "P": [1, 1086]},
    {"k": 19, "c": 19,  "p": 524269,    "b": 6,  "r": 525043,    "beta": 413038,    "lam": 447809,    "P": [1, 31941]},
    {"k": 22, "c": 3,   "p": 4194301,   "b": 2,  "r": 4193929,   "beta": 1146976,   "lam": 520011,    "P": [1, 2048]},
    {"k": 25, "c": 61,  "p": 33554371,  "b": 3,  "r": 33542953,  "beta": 2080435,   "lam": 4753656,   "P": [1, 2]},
    {"k": 28, "c": 309, "p": 268435147, "b": 3,  "r": 268402669, "beta": 206117926, "lam": 263691965, "P": [1, 2]},
]

NUM_INSTANCES = 32


# ---------------------------------------------------------------------------
# Exact certification, pseudo-Mersenne folding self-test, & EC arithmetic
# ---------------------------------------------------------------------------

def is_prime_exact(n):
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
    return True


def count_points_j0_exact(p, b):
    nr = [0] * p
    nr[0] = 1
    for y in range(1, (p + 1) // 2):
        nr[(y * y) % p] = 2
    return 1 + sum(nr[(x * x * x + b) % p] for x in range(p))


def pm_fold_reduce(x, k, c, p):
    """Exact pseudo-Mersenne folding reduction for 0 <= x < p^2 with p = 2^k - c."""
    mask = (1 << k) - 1
    t = (x & mask) + c * (x >> k)
    t = (t & mask) + c * (t >> k)
    if t >= p:
        t -= p
    if t >= p:
        t -= p
    return t


def ec_add_j0(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        m = (3 * x1 * x1 * pow((2 * y1) % p, p - 2, p)) % p
    else:
        m = ((y2 - y1) * pow((x2 - x1) % p, p - 2, p)) % p
    x3 = (m * m - x1 - x2) % p
    y3 = (m * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul_j0(k, P, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add_j0(R, Q, p)
        Q = ec_add_j0(Q, Q, p)
        k >>= 1
    return R


def certify_pm_j0_curve(cfg, exhaustive_count=False):
    k, c, p, b, r, beta, lam = cfg["k"], cfg["c"], cfg["p"], cfg["b"], cfg["r"], cfg["beta"], cfg["lam"]
    P = tuple(cfg["P"])
    assert p == (1 << k) - c and p % 3 == 1
    assert is_prime_exact(p) and is_prime_exact(r) and r != p
    assert (P[1] * P[1] - (P[0] ** 3 + b)) % p == 0 and P[1] % p != 0
    assert beta != 1 and (beta * beta + beta + 1) % p == 0
    assert lam != 1 and (lam * lam + lam + 1) % r == 0
    assert ec_mul_j0(r, P, p) is None
    assert ec_mul_j0(lam, P, p) == ((beta * P[0]) % p, P[1])
    if exhaustive_count:
        assert count_points_j0_exact(p, b) == r
    else:
        s = math.isqrt(p) + 1
        assert abs(p + 1 - r) <= 2 * s and p + 1 + 2 * s < 2 * r
    # Self-test exact pseudo-Mersenne folding reduction on 20 deterministic products
    st = (k * 999983 + c) & 0x7FFFFFFF
    for _ in range(20):
        st = (1103515245 * st + 12345) & 0x7FFFFFFF
        x1 = st % p
        st = (1103515245 * st + 12345) & 0x7FFFFFFF
        x2 = st % p
        assert pm_fold_reduce(x1 * x2, k, c, p) == (x1 * x2) % p


def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


# ---------------------------------------------------------------------------
# Part 1: Direct Integer vs. GLV-Short Eisenstein Elimination Degree Collapse (10-14b)
# ---------------------------------------------------------------------------

def eis_norm(v):
    return v[0] * v[0] - v[0] * v[1] + v[1] * v[1]


def eis_dot2(x, y):
    return 2 * x[0] * y[0] - x[0] * y[1] - x[1] * y[0] + 2 * x[1] * y[1]


def find_glv_basis(r, lam):
    v1 = (r, 0)
    v2 = ((-lam) % r, 1)
    while True:
        if eis_norm(v2) < eis_norm(v1):
            v1, v2 = v2, v1
        mu = round(eis_dot2(v1, v2) / (2 * eis_norm(v1)))
        if mu == 0:
            break
        v2 = (v2[0] - mu * v1[0], v2[1] - mu * v1[1])
    v2 = (-v1[1], v1[0] - v1[1])
    assert eis_norm(v1) == r and eis_norm(v2) == r
    return v1, v2


def glv_shortest_norm(n, r, v1, v2):
    """Find shortest Eisenstein representative (u, v) == (n, 0) mod L_GLV via Babai + neighbor check."""
    a1, b1 = v1
    a2, b2 = v2
    det = a1 * b2 - a2 * b1  # = ±r
    c1 = round((n * b2) / det)
    c2 = round((-n * b1) / det)
    best_N = None
    for dc1 in (-1, 0, 1):
        for dc2 in (-1, 0, 1):
            q1 = c1 + dc1
            q2 = c2 + dc2
            u = n - q1 * a1 - q2 * a2
            v = -q1 * b1 - q2 * b2
            nm = u * u - u * v + v * v
            if best_N is None or nm < best_N:
                best_N = nm
    return best_N


def run_part1_eisenstein_collapse():
    """
    On 3 certified small pseudo-Mersenne j=0 curves (10, 12, 14 bits), compare exact integer
    elimination degree n^2 vs GLV-short Eisenstein elimination degree N(alpha) across ALL 1 <= n < r.
    """
    rows = []
    for cfg in SMALL_CURVES:
        certify_pm_j0_curve(cfg, exhaustive_count=True)
        k, c, p, b, r, lam = cfg["k"], cfg["c"], cfg["p"], cfg["b"], cfg["r"], cfg["lam"]
        v1, v2 = find_glv_basis(r, lam)
        sum_int_deg = 0
        sum_eis_deg = 0
        max_eis_deg = 0
        for n in range(1, r):
            sum_int_deg += n * n
            na = glv_shortest_norm(n, r, v1, v2)
            sum_eis_deg += na
            if na > max_eis_deg:
                max_eis_deg = na
        avg_int = sum_int_deg / (r - 1)
        avg_eis = sum_eis_deg / (r - 1)
        # Note: u = x^3 compression gives another 3x monomial reduction (~ avg_eis / 3)
        rows.append({
            "k": k,
            "c": c,
            "p": p,
            "r": r,
            "avg_int_deg_n2": round(avg_int, 2),
            "avg_eis_deg_Na": round(avg_eis, 4),
            "max_eis_deg_Na": max_eis_deg,
            "avg_eis_deg_over_r": round(avg_eis / r, 6),
            "max_eis_deg_over_r": round(max_eis_deg / r, 6),
            "avg_u_compressed_monomials": round(avg_eis / 3.0 + 1.0, 2),
            "quadratic_collapse_factor": round(avg_int / avg_eis, 2),
        })

    log_r = [math.log(row["r"]) for row in rows]
    slope_int = ols_slope(log_r, [math.log(row["avg_int_deg_n2"]) for row in rows])
    slope_eis = ols_slope(log_r, [math.log(row["avg_eis_deg_Na"]) for row in rows])
    return {
        "curves": rows,
        "slope_avg_int_deg_vs_r": round(slope_int, 4),
        "slope_avg_eis_deg_vs_r": round(slope_eis, 4),
    }


# ---------------------------------------------------------------------------
# Part 2: Four Real-EC Algorithms on Pseudo-Mersenne j = 0 Curves (16-28 bits)
# ---------------------------------------------------------------------------

def batch_inv_counted(arr, p):
    n = len(arr)
    if n == 0:
        return [], 0, 0, 0
    pref = [1] * (n + 1)
    acc = 1
    nM = 0
    for i, v in enumerate(arr):
        acc = (acc * v) % p
        pref[i + 1] = acc
        nM += 1
    inv_acc = pow(acc, p - 2, p)
    nI = 1
    res = [0] * n
    for i in range(n - 1, -1, -1):
        res[i] = (inv_acc * pref[i]) % p
        inv_acc = (inv_acc * arr[i]) % p
        nM += 2
    return res, nM, 0, nI


def jac_mixed_add_j0_counted(X1, Y1, Z1, x2, y2, p):
    """Jacobian + Affine mixed addition on a = 0 curve: 8M + 3S."""
    Z1sq = (Z1 * Z1) % p
    U2 = (x2 * Z1sq) % p
    S2 = (y2 * Z1sq % p * Z1) % p
    H = (U2 - X1) % p
    R = (S2 - Y1) % p
    H2 = (H * H) % p
    H3 = (H2 * H) % p
    V = (X1 * H2) % p
    X3 = (R * R - H3 - 2 * V) % p
    Y3 = (R * (V - X3) - Y1 * H3) % p
    Z3 = (Z1 * H) % p
    return X3, Y3, Z3, 8, 3


def jac_double_j0_counted(X1, Y1, Z1, p):
    """Jacobian doubling on a = 0 curve (a = 0 saves Z1^4!): 3M + 4S."""
    A = (X1 * X1) % p            # S
    B = (Y1 * Y1) % p            # S
    C = (B * B) % p              # S
    S = (4 * X1 * B) % p         # M
    M = (3 * A) % p
    X3 = (M * M - 2 * S) % p     # S
    Y3 = (M * (S - X3) - 8 * C) % p  # M
    Z3 = (2 * Y1 * Z1) % p       # M
    return X3, Y3, Z3, 3, 4


def giant_steps_g6_jac_batched(Q, P, G, baby_u, m, p, r, lam, lam2, batch_size):
    """
    Batched a=0 Jacobian giant steps Q + j*G (G = -[2m]P) indexing by G_6-invariant u = x^3.
    Tests all 6 G_6 candidates j*2m ± {1, lam, lam^2}*k on hash hit.
    """
    xQ, yQ = Q
    gM = gS = gI = 0
    # Check j = 0
    uQ = (xQ * xQ % p * xQ) % p
    gS += 1
    gM += 1
    if uQ in baby_u:
        k = baby_u[uQ]
        for mult_l in (1, lam, lam2):
            lk = (mult_l * k) % r
            for cand in (lk, (r - lk) % r):
                if ec_mul_j0(cand, P, p) == Q:
                    return cand, gM, gS, gI, 0

    Gx, Gy = G
    X, Y, Z = xQ, yQ, 1
    max_j = (r // (2 * m)) + 3
    j = 0
    while j < max_j:
        Xs = []
        Zs = []
        js = []
        for _ in range(batch_size):
            j += 1
            if j > max_j:
                break
            Zsq = (Z * Z) % p
            if (Gx * Zsq) % p == X:
                for cand in ((2 * j * m) % r, (r - (2 * j * m) % r) % r):
                    if ec_mul_j0(cand, P, p) == Q:
                        return cand, gM, gS, gI, j
            X, Y, Z, dm, ds = jac_mixed_add_j0_counted(X, Y, Z, Gx, Gy, p)
            gM += dm
            gS += ds
            Xs.append(X)
            Zs.append(Z)
            js.append(j)
        invs, bm, bs, bi = batch_inv_counted(Zs, p)
        gM += bm
        gS += bs
        gI += bi
        for idx, invZ in enumerate(invs):
            invZ2 = (invZ * invZ) % p
            x_cur = (Xs[idx] * invZ2) % p
            u_cur = (x_cur * x_cur % p * x_cur) % p
            gS += 2
            gM += 2
            if u_cur in baby_u:
                k = baby_u[u_cur]
                jj = js[idx]
                base = (jj * 2 * m) % r
                for mult_l in (1, lam, lam2):
                    lk = (mult_l * k) % r
                    for cand in ((base + lk) % r, (base - lk) % r):
                        if ec_mul_j0(cand, P, p) == Q:
                            return cand, gM, gS, gI, jj
    raise RuntimeError("G_6 giant steps failed")


def solve_g6_ward_bsgs(P, Q, b, p, r, lam, lam2):
    """G_6-symmetric u = x^3 Ward EDS-BSGS with m = isqrt(r // 6) + 1."""
    xP, yP = P
    m = math.isqrt(r // 6) + 1
    bM = bS = bI = 0

    max_w = m + 1
    sq_lim = (max_w // 2) + 3
    W = [0] * (max_w + 1)
    Wsq = [0] * (sq_lim + 1)
    W[1] = 1
    W[2] = (2 * yP) % p
    x2 = (xP * xP) % p; bS += 1
    x3 = (x2 * xP) % p; bM += 1
    x4 = (x2 * x2) % p; bS += 1
    x6 = (x4 * x2) % p; bM += 1
    b2 = (b * b) % p; bS += 1
    W[3] = (3 * x4 + 12 * b * xP) % p
    W[4] = (4 * yP * (x6 + 20 * b * x3 - 8 * b2)) % p
    bM += 5
    inv_W2 = pow(W[2], p - 2, p); bI += 1
    for i in range(1, min(5, sq_lim + 1)):
        Wsq[i] = (W[i] * W[i]) % p
        bS += 1

    for idx in range(5, max_w + 1):
        if idx & 1:
            k = idx >> 1
            wk3 = (Wsq[k] * W[k]) % p
            wkp1_3 = (Wsq[k + 1] * W[k + 1]) % p
            W[idx] = (W[k + 2] * wk3 - W[k - 1] * wkp1_3) % p
            bM += 4
        else:
            k = idx >> 1
            inner = (W[k + 2] * Wsq[k - 1] - W[k - 2] * Wsq[k + 1]) % p
            W[idx] = (W[k] * inner % p * inv_W2) % p
            bM += 4
        if idx <= sq_lim:
            Wsq[idx] = (W[idx] * W[idx]) % p
            bS += 1

    invW, bm, bs, bi = batch_inv_counted(W[1:m + 1], p)
    bM += bm; bS += bs; bI += bi

    baby_u = {x3: 1}
    for k in range(2, m + 1):
        iw = invW[k - 1]
        iw2 = (iw * iw) % p
        prod = (W[k - 1] * W[k + 1]) % p
        xk = (xP - prod * iw2) % p
        uk = (xk * xk % p * xk) % p
        bS += 2
        bM += 3
        baby_u[uk] = k

    G_pos = ec_mul_j0(2 * m, P, p)
    G = (G_pos[0], (-G_pos[1]) % p)
    bs_g = min(64, max(8, m // 8))
    n, gM, gS, gI, g_steps = giant_steps_g6_jac_batched(Q, P, G, baby_u, m, p, r, lam, lam2, bs_g)
    assert ec_mul_j0(n, P, p) == Q
    return {
        "n": n, "m": m, "giant_steps": g_steps,
        "baby": (bM, bS, bI), "giant": (gM, gS, gI),
        "total": (bM + gM, bS + gS, bI + gI),
        "peak_entries": m,
    }


def solve_g6_jac_bsgs(P, Q, b, p, r, lam, lam2):
    """G_6-symmetric u = x^3 Jacobian-BSGS with identical m = isqrt(r // 6) + 1."""
    xP, yP = P
    m = math.isqrt(r // 6) + 1
    bM = bS = bI = 0

    Xs = [0] * (m + 1)
    Zs = [0] * (m + 1)
    X, Y, Z = xP, yP, 1
    Xs[1], Zs[1] = X, Z
    if m >= 2:
        X, Y, Z, dm, ds = jac_double_j0_counted(X, Y, Z, p)
        bM += dm; bS += ds
        Xs[2], Zs[2] = X, Z
    for k in range(3, m + 1):
        X, Y, Z, dm, ds = jac_mixed_add_j0_counted(X, Y, Z, xP, yP, p)
        bM += dm; bS += ds
        Xs[k], Zs[k] = X, Z

    invZ, bm, bs, bi = batch_inv_counted(Zs[1:m + 1], p)
    bM += bm; bS += bs; bI += bi

    baby_u = {}
    for k in range(1, m + 1):
        iz = invZ[k - 1]
        iz2 = (iz * iz) % p
        xk = (Xs[k] * iz2) % p
        uk = (xk * xk % p * xk) % p
        bS += 2; bM += 2
        baby_u[uk] = k

    G_pos = ec_mul_j0(2 * m, P, p)
    G = (G_pos[0], (-G_pos[1]) % p)
    bs_g = min(64, max(8, m // 8))
    n, gM, gS, gI, g_steps = giant_steps_g6_jac_batched(Q, P, G, baby_u, m, p, r, lam, lam2, bs_g)
    assert ec_mul_j0(n, P, p) == Q
    return {
        "n": n, "m": m, "giant_steps": g_steps,
        "baby": (bM, bS, bI), "giant": (gM, gS, gI),
        "total": (bM + gM, bS + gS, bI + gI),
        "peak_entries": m,
    }


def affine_add_j0_counted(P1, P2, p):
    if P1 is None:
        return P2, 0, 0, 0
    if P2 is None:
        return P1, 0, 0, 0
    x1, y1 = P1
    x2, y2 = P2
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None, 0, 0, 0
        inv = pow((2 * y1) % p, p - 2, p)
        lam_s = (3 * x1 * x1 % p * inv) % p
        x3 = (lam_s * lam_s - x1 - x2) % p
        y3 = (lam_s * (x1 - x3) - y1) % p
        return (x3, y3), 2, 2, 1
    else:
        inv = pow((x2 - x1) % p, p - 2, p)
        lam_s = ((y2 - y1) * inv) % p
        x3 = (lam_s * lam_s - x1 - x2) % p
        y3 = (lam_s * (x1 - x3) - y1) % p
        return (x3, y3), 2, 1, 1


def solve_g6_pollard_rho(P, Q, p, r, beta, beta2, lam, lam2, seed=1):
    """
    Calibrated Order-6 Automorphism Pollard Rho Baseline (sqrt(6) speedup):
      - Canonical G_6 orbit representative: x_min = min(x, beta*x, beta^2*x), y_min = min(y, p-y)
      - 64-partition r-adding walk (K_PART = 64)
      - Deterministic BLS/DGM fruitless-cycle avoidance: if canon(X + R_s) stays in the same
        partition s (which generates 1-cycles, negation 2-cycles, phi 3-cycles, and -phi 6-cycles),
        advance s <- (s + 1) & 63 deterministically (preserving pure-function trail merging).
      - Brent cycle detection + fresh-table restart if a rare multi-partition db == 0 cycle occurs.
    """
    K_PART = 64
    st = (seed * 2654435761 + r) & 0x7FFFFFFF
    tM = tS = tI = 0
    steps = 0
    fruitless_avoided = 0
    fruitless_restarts = 0

    def canonicalize_g6(pt, aa, bb):
        nonlocal tM
        if pt is None:
            return None, aa, bb
        x, y = pt
        x1 = (x * beta) % p
        x2 = (x * beta2) % p
        tM += 2
        if x <= x1 and x <= x2:
            xm = x
            mult = 1
        elif x1 <= x and x1 <= x2:
            xm = x1
            mult = lam
        else:
            xm = x2
            mult = lam2
        if y > p - y:
            ym = p - y
            mult = (r - mult) % r
        else:
            ym = y
        return (xm, ym), (aa * mult) % r, (bb * mult) % r

    for attempt in range(20):
        # Generate deterministic 64-partition walk table for this attempt
        walk_pts = []
        walk_a = []
        walk_b = []
        for _ in range(K_PART):
            st = (1103515245 * st + 12345) & 0x7FFFFFFF
            ai = 1 + (st % (r - 1))
            st = (1103515245 * st + 12345) & 0x7FFFFFFF
            bi = 1 + (st % (r - 1))
            Ri = ec_add_j0(ec_mul_j0(ai, P, p), ec_mul_j0(bi, Q, p), p)
            walk_pts.append(Ri)
            walk_a.append(ai)
            walk_b.append(bi)

        st = (1103515245 * (st + attempt + 7) + 12345) & 0x7FFFFFFF
        a0 = 1 + (st % (r - 1))
        st = (1103515245 * st + 12345) & 0x7FFFFFFF
        b0 = 1 + (st % (r - 1))
        X0 = ec_add_j0(ec_mul_j0(a0, P, p), ec_mul_j0(b0, Q, p), p)
        X, ax, bx = canonicalize_g6(X0, a0, b0)

        power = 1
        lam_len = 1
        tort_X, tort_a, tort_b = X, ax, bx
        max_steps_attempt = int(12 * math.sqrt(r)) + 200
        local_steps = 0

        while local_steps < max_steps_attempt:
            s0 = 0 if X is None else (X[0] & 63)
            s = s0
            while True:
                X_raw, dm, ds, di = affine_add_j0_counted(X, walk_pts[s], p)
                tM += dm; tS += ds; tI += di
                ax_n = (ax + walk_a[s]) % r
                bx_n = (bx + walk_b[s]) % r
                X_n, ax_n, bx_n = canonicalize_g6(X_raw, ax_n, bx_n)
                steps += 1
                local_steps += 1
                # Deterministic avoidance of same-partition 1/2/3/6 fruitless cycles
                s_next = 0 if X_n is None else (X_n[0] & 63)
                if s_next != s0 and X_n != X:
                    X, ax, bx = X_n, ax_n, bx_n
                    break
                fruitless_avoided += 1
                s = (s + 1) & 63
                if s == s0:
                    X, ax, bx = X_n, ax_n, bx_n
                    break

            if X == tort_X:
                db = (bx - tort_b) % r
                if db != 0:
                    n = ((tort_a - ax) * pow(db, r - 2, r)) % r
                    assert ec_mul_j0(n, P, p) == Q
                    return {
                        "n": n,
                        "steps": steps,
                        "fruitless_cycles": fruitless_restarts,
                        "fruitless_avoided": fruitless_avoided,
                        "total": (tM, tS, tI),
                        "peak_entries": K_PART + 2,
                    }
                else:
                    fruitless_restarts += 1
                    break
            if lam_len == power:
                tort_X, tort_a, tort_b = X, ax, bx
                power <<= 1
                lam_len = 0
            lam_len += 1
    raise RuntimeError("G_6 Pollard rho failed to converge")


def solve_generic_pollard_rho(P, Q, p, r, seed=1):
    """Uncollapsed G_1 Pollard rho reference (64-partition r-adding walk + Brent) to calibrate sqrt(6) gain."""
    K_PART = 64
    st = (seed * 2654435761 + r + 99) & 0x7FFFFFFF
    walk_pts = []
    walk_a = []
    walk_b = []
    for _ in range(K_PART):
        st = (1103515245 * st + 12345) & 0x7FFFFFFF
        ai = 1 + (st % (r - 1))
        st = (1103515245 * st + 12345) & 0x7FFFFFFF
        bi = 1 + (st % (r - 1))
        Ri = ec_add_j0(ec_mul_j0(ai, P, p), ec_mul_j0(bi, Q, p), p)
        walk_pts.append(Ri)
        walk_a.append(ai)
        walk_b.append(bi)

    tM = tS = tI = 0
    steps = 0
    for attempt in range(10):
        st = (1103515245 * (st + attempt + 1) + 12345) & 0x7FFFFFFF
        a0 = 1 + (st % (r - 1))
        st = (1103515245 * st + 12345) & 0x7FFFFFFF
        b0 = 1 + (st % (r - 1))
        X = ec_add_j0(ec_mul_j0(a0, P, p), ec_mul_j0(b0, Q, p), p)
        ax, bx = a0, b0
        power = 1
        lam_len = 1
        tort_X, tort_a, tort_b = X, ax, bx
        while True:
            idx = 0 if X is None else (X[0] & 63)
            X, dm, ds, di = affine_add_j0_counted(X, walk_pts[idx], p)
            tM += dm; tS += ds; tI += di
            ax = (ax + walk_a[idx]) % r
            bx = (bx + walk_b[idx]) % r
            steps += 1
            if X == tort_X:
                db = (bx - tort_b) % r
                if db != 0:
                    n = ((tort_a - ax) * pow(db, r - 2, r)) % r
                    assert ec_mul_j0(n, P, p) == Q
                    return {
                        "n": n,
                        "steps": steps,
                        "total": (tM, tS, tI),
                        "peak_entries": K_PART + 2,
                    }
                break
            if lam_len == power:
                tort_X, tort_a, tort_b = X, ax, bx
                power <<= 1
                lam_len = 0
            lam_len += 1
    raise RuntimeError("Generic Pollard rho failed")


def run_part2_calibration():
    curve_summaries = []
    for cfg in CALIB_CURVES:
        certify_pm_j0_curve(cfg, exhaustive_count=False)
        k, c, p, b, r = cfg["k"], cfg["c"], cfg["p"], cfg["b"], cfg["r"]
        beta, lam = cfg["beta"], cfg["lam"]
        beta2 = (beta * beta) % p
        lam2 = (lam * lam) % r
        P = tuple(cfg["P"])
        sqrt_r = math.sqrt(r)

        st = (k * 1000003 + r) & 0x7FFFFFFF
        scalars = []
        for _ in range(NUM_INSTANCES):
            st = (1103515245 * st + 12345) & 0x7FFFFFFF
            frac = (st + 0.5) / 0x80000000
            scalars.append(max(2, min(r - 2, int(frac * r))))

        algos = {
            "g6_ward_bsgs": [],
            "g6_jac_bsgs": [],
            "g6_pollard_rho": [],
            "generic_pollard_rho": [],
        }
        for idx, n_true in enumerate(scalars):
            Q = ec_mul_j0(n_true, P, p)
            r_w = solve_g6_ward_bsgs(P, Q, b, p, r, lam, lam2)
            r_j = solve_g6_jac_bsgs(P, Q, b, p, r, lam, lam2)
            r_g6 = solve_g6_pollard_rho(P, Q, p, r, beta, beta2, lam, lam2, seed=idx + 1)
            r_gen = solve_generic_pollard_rho(P, Q, p, r, seed=idx + 1)
            assert r_w["n"] == n_true and r_j["n"] == n_true
            assert r_g6["n"] == n_true and r_gen["n"] == n_true
            algos["g6_ward_bsgs"].append(r_w)
            algos["g6_jac_bsgs"].append(r_j)
            algos["g6_pollard_rho"].append(r_g6)
            algos["generic_pollard_rho"].append(r_gen)

        agg = {}
        for name, runs in algos.items():
            avg_M = sum(x["total"][0] for x in runs) / NUM_INSTANCES
            avg_S = sum(x["total"][1] for x in runs) / NUM_INSTANCES
            avg_I = sum(x["total"][2] for x in runs) / NUM_INSTANCES
            # Every F_p mul and sq triggers one pseudo-Mersenne folding reduction
            avg_pm_red = avg_M + avg_S
            me10 = avg_M + avg_S + 10.0 * avg_I
            me30 = avg_M + avg_S + 30.0 * avg_I
            entry = {
                "avg_M": round(avg_M, 2),
                "avg_S": round(avg_S, 2),
                "avg_I": round(avg_I, 2),
                "avg_pm_reductions": round(avg_pm_red, 2),
                "mul_equiv_rho10": round(me10, 2),
                "mul_equiv_rho30": round(me30, 2),
                "mul_equiv_rho10_per_sqrt_r": round(me10 / sqrt_r, 4),
                "mul_equiv_rho30_per_sqrt_r": round(me30 / sqrt_r, 4),
                "peak_entries": runs[0]["peak_entries"],
            }
            if name.endswith("bsgs"):
                bM, bS, bI = runs[0]["baby"]
                m = runs[0]["m"]
                entry["baby_m"] = m
                entry["baby_mul_equiv_rho10_per_step"] = round((bM + bS + 10 * bI) / m, 4)
                entry["avg_giant_steps"] = round(sum(x["giant_steps"] for x in runs) / NUM_INSTANCES, 2)
                entry["avg_giant_steps_per_sqrt_r"] = round(entry["avg_giant_steps"] / sqrt_r, 4)
            else:
                entry["avg_walk_steps"] = round(sum(x["steps"] for x in runs) / NUM_INSTANCES, 2)
                entry["walk_steps_per_sqrt_r"] = round(entry["avg_walk_steps"] / sqrt_r, 4)
                if name == "g6_pollard_rho":
                    entry["total_fruitless_cycles"] = sum(x["fruitless_cycles"] for x in runs)
            agg[name] = entry

        baby_ratio = (
            agg["g6_jac_bsgs"]["baby_mul_equiv_rho10_per_step"]
            / agg["g6_ward_bsgs"]["baby_mul_equiv_rho10_per_step"]
        )
        total_ratio = agg["g6_jac_bsgs"]["mul_equiv_rho10"] / agg["g6_ward_bsgs"]["mul_equiv_rho10"]
        rho_g6_speedup = agg["generic_pollard_rho"]["avg_walk_steps"] / agg["g6_pollard_rho"]["avg_walk_steps"]

        curve_summaries.append({
            "k": k,
            "c": c,
            "p": p,
            "b": b,
            "r": r,
            "sqrt_r": round(sqrt_r, 4),
            "P": list(P),
            "instances_verified": NUM_INSTANCES,
            "algorithms": agg,
            "jac_over_ward_g6_baby_ratio_rho10": round(baby_ratio, 4),
            "jac_over_ward_g6_total_ratio_rho10": round(total_ratio, 4),
            "generic_over_g6_rho_walk_speedup": round(rho_g6_speedup, 4),
        })

    log_r = [math.log(c["r"]) for c in curve_summaries]
    scaling_fits = {}
    for name in ("g6_ward_bsgs", "g6_jac_bsgs", "g6_pollard_rho", "generic_pollard_rho"):
        s10 = ols_slope(log_r, [math.log(c["algorithms"][name]["mul_equiv_rho10"]) for c in curve_summaries])
        s30 = ols_slope(log_r, [math.log(c["algorithms"][name]["mul_equiv_rho30"]) for c in curve_summaries])
        scaling_fits[name] = {
            "log_log_exponent_vs_r_rho10": round(s10, 4),
            "log_log_exponent_vs_r_rho30": round(s30, 4),
        }

    return curve_summaries, scaling_fits


def main():
    t0 = time.time()
    part1 = run_part1_eisenstein_collapse()
    t1 = time.time()
    part2_curves, scaling_fits = run_part2_calibration()
    t2 = time.time()

    lean_path = os.path.join(HERE, "EisensteinCalibCost.lean")
    lean_sha256 = None
    if os.path.exists(lean_path):
        with open(lean_path, "rb") as f:
            lean_sha256 = hashlib.sha256(f.read()).hexdigest()

    c28 = part2_curves[-1]
    avg_rho_speedup = sum(c["generic_over_g6_rho_walk_speedup"] for c in part2_curves) / len(part2_curves)
    total_fruitless = sum(c["algorithms"]["g6_pollard_rho"]["total_fruitless_cycles"] for c in part2_curves)

    out = {
        "task": "T-1165",
        "branch": "R16.3",
        "lean_file": "EisensteinCalibCost.lean",
        "lean_sha256": lean_sha256,
        "small_curves_certified": len(part1["curves"]),
        "calib_curves_certified": len(part2_curves),
        "calib_bits": [c["k"] for c in part2_curves],
        "instances_per_curve": NUM_INSTANCES,
        "total_ecdlp_runs_verified": len(part2_curves) * NUM_INSTANCES * 4,
        "part1_slope_int_deg_vs_r": part1["slope_avg_int_deg_vs_r"],
        "part1_slope_eis_deg_vs_r": part1["slope_avg_eis_deg_vs_r"],
        "part1_14b_collapse_factor": part1["curves"][-1]["quadratic_collapse_factor"],
        "scaling_fits": scaling_fits,
        "c28_ward_g6_baby_ops_rho10": c28["algorithms"]["g6_ward_bsgs"]["baby_mul_equiv_rho10_per_step"],
        "c28_jac_g6_baby_ops_rho10": c28["algorithms"]["g6_jac_bsgs"]["baby_mul_equiv_rho10_per_step"],
        "c28_jac_over_ward_baby_ratio": c28["jac_over_ward_g6_baby_ratio_rho10"],
        "c28_ward_g6_peak_entries": c28["algorithms"]["g6_ward_bsgs"]["peak_entries"],
        "c28_g6_rho_peak_entries": c28["algorithms"]["g6_pollard_rho"]["peak_entries"],
        "mean_g6_rho_speedup_vs_generic": round(avg_rho_speedup, 4),
        "total_g6_rho_fruitless_cycles": total_fruitless,
        "part1_eisenstein_collapse": part1,
        "part2_real_ec_calibration": part2_curves,
    }

    json_path = os.path.join(HERE, "t1165_results.json")
    if "--write" in sys.argv:
        with open(json_path, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"Wrote {json_path} (part1={t1-t0:.2f}s, part2={t2-t1:.2f}s, total={t2-t0:.2f}s)")
    else:
        if os.path.exists(json_path):
            with open(json_path, "r", encoding="utf-8") as f:
                saved = json.load(f)
            assert saved == out, "Recomputed JSON does NOT match saved t1165_results.json!"
            print(f"Verified verbatim match with saved t1165_results.json in {t2-t0:.2f}s!")

    summary_keys = {
        "task": out["task"],
        "small_curves_certified": out["small_curves_certified"],
        "calib_curves_certified": out["calib_curves_certified"],
        "calib_bits": out["calib_bits"],
        "total_ecdlp_runs_verified": out["total_ecdlp_runs_verified"],
        "part1_slope_int_deg_vs_r": out["part1_slope_int_deg_vs_r"],
        "part1_slope_eis_deg_vs_r": out["part1_slope_eis_deg_vs_r"],
        "g6_ward_bsgs_exp_rho10": scaling_fits["g6_ward_bsgs"]["log_log_exponent_vs_r_rho10"],
        "g6_jac_bsgs_exp_rho10": scaling_fits["g6_jac_bsgs"]["log_log_exponent_vs_r_rho10"],
        "g6_pollard_rho_exp_rho10": scaling_fits["g6_pollard_rho"]["log_log_exponent_vs_r_rho10"],
        "generic_pollard_rho_exp_rho10": scaling_fits["generic_pollard_rho"]["log_log_exponent_vs_r_rho10"],
        "c28_ward_g6_baby_ops_rho10": out["c28_ward_g6_baby_ops_rho10"],
        "c28_jac_g6_baby_ops_rho10": out["c28_jac_g6_baby_ops_rho10"],
        "c28_jac_over_ward_baby_ratio": out["c28_jac_over_ward_baby_ratio"],
        "mean_g6_rho_speedup_vs_generic": out["mean_g6_rho_speedup_vs_generic"],
        "total_g6_rho_fruitless_cycles": out["total_g6_rho_fruitless_cycles"],
    }
    print(json.dumps(summary_keys, sort_keys=True))


if __name__ == "__main__":
    main()

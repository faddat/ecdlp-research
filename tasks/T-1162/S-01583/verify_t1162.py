#!/usr/bin/env python3
"""
T-1162 (R23.3): Real-EC calibration of division-polynomial elimination and
Ward-recurrence EDS-BSGS vs. Jacobian-BSGS, Affine-BSGS, and Pollard rho (10-28 bits).

Pure Python 3 stdlib (< 30 s locally, < 90 s in sandbox).
100% real F_p arithmetic with explicit separate accounting of F_p multiplications (M),
squarings (S), inversions (I), field-mul equivalents (at rho = 10 and rho = 30),
and peak memory (group/coordinate entries). Every recovered scalar is verified by [n]P == Q.
"""

import hashlib
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

# Small unconditionally certified curves (10-14 bits) for Part 1: direct division-polynomial scaling
SMALL_CURVES = [
    {"bits": 10, "p": 523,  "a": -3, "b": 38, "r": 547,  "P": [1, 6]},
    {"bits": 12, "p": 2063, "a": -3, "b": 38, "r": 2081, "P": [1, 6]},
    {"bits": 14, "p": 8219, "a": -3, "b": 16, "r": 8221, "P": [10, 132]},
]

# 5 unconditionally certified ordinary prime-order curves spanning 16-28 bits for Part 2
CALIB_CURVES = [
    {"bits": 16, "p": 32779,     "a": -3, "b": 10, "r": 33091,     "P": [3, 8430]},
    {"bits": 19, "p": 262187,    "a": -3, "b": 7,  "r": 262151,    "P": [2, 3]},
    {"bits": 22, "p": 2097223,   "a": -3, "b": 6,  "r": 2099963,   "P": [1, 2]},
    {"bits": 25, "p": 16777331,  "a": -3, "b": 9,  "r": 16784279,  "P": [2, 1399243]},
    {"bits": 28, "p": 134218039, "a": -3, "b": 23, "r": 134232143, "P": [1, 59069400]},
]

NUM_INSTANCES = 32


# ---------------------------------------------------------------------------
# Basic exact certification & real EC arithmetic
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


def count_points_exact(p, a, b):
    n_roots = [0] * p
    n_roots[0] = 1
    for y in range(1, (p + 1) // 2):
        n_roots[(y * y) % p] = 2
    total = 1
    for x in range(p):
        total += n_roots[(x * x * x + a * x + b) % p]
    return total


def ec_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * pow((2 * y1) % p, p - 2, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, p - 2, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, a, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def certify_curve_small(cfg):
    p, a, b, r = cfg["p"], cfg["a"], cfg["b"], cfg["r"]
    P = tuple(cfg["P"])
    assert is_prime_exact(p) and is_prime_exact(r)
    assert (4 * a * a * a + 27 * b * b) % p != 0
    assert count_points_exact(p, a, b) == r
    assert r != p and (p + 1 - r) not in (0, 1)
    assert (P[1] * P[1] - (P[0] ** 3 + a * P[0] + b)) % p == 0
    assert ec_mul(r, P, a, p) is None


def certify_curve_hasse(cfg):
    """Unconditional prime-order certification via trial division + [r]P=O + Hasse uniqueness."""
    p, a, b, r = cfg["p"], cfg["a"], cfg["b"], cfg["r"]
    P = tuple(cfg["P"])
    assert is_prime_exact(p) and is_prime_exact(r)
    assert (4 * a * a * a + 27 * b * b) % p != 0
    assert r != p and (p + 1 - r) not in (0, 1)
    assert (P[1] * P[1] - (P[0] ** 3 + a * P[0] + b)) % p == 0
    assert P[1] % p != 0
    assert ec_mul(r, P, a, p) is None
    # Hasse uniqueness bound (proved in EDSCostCalibration.lean: hasse_prime_order_unique)
    s = math.isqrt(p) + 1
    assert abs(p + 1 - r) <= 2 * s, "r outside Hasse interval"
    assert p + 1 + 2 * s < 2 * r, "2*r must exceed upper Hasse bound for uniqueness"


def ols_slope(xs, ys):
    """Ordinary least squares slope of ys vs xs."""
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den


# ---------------------------------------------------------------------------
# Part 1: Direct Univariate Division Polynomial Construction & Root-Finding over F_p[X]
# ---------------------------------------------------------------------------

def poly_trim(A, p):
    A = [c % p for c in A]
    while A and A[-1] == 0:
        A.pop()
    return A


def poly_add(A, B, p):
    n = max(len(A), len(B))
    out = [0] * n
    for i in range(len(A)):
        out[i] = (out[i] + A[i]) % p
    for i in range(len(B)):
        out[i] = (out[i] + B[i]) % p
    return poly_trim(out, p)


def poly_sub(A, B, p):
    n = max(len(A), len(B))
    out = [0] * n
    for i in range(len(A)):
        out[i] = (out[i] + A[i]) % p
    for i in range(len(B)):
        out[i] = (out[i] - B[i]) % p
    return poly_trim(out, p)


def poly_mul(A, B, p, cnt):
    if not A or not B:
        return []
    out = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                if bj:
                    out[i + j] = (out[i + j] + ai * bj) % p
                    cnt[0] += 1  # M
    return poly_trim(out, p)


def poly_sq(A, p, cnt):
    return poly_mul(A, A, p, cnt)


def poly_eval_horner(A, x, p, cnt):
    acc = 0
    for c in reversed(A):
        acc = (acc * x + c) % p
        cnt[0] += 1
    return acc


def poly_mod(A, B, p, cnt):
    A = list(A)
    degB = len(B) - 1
    inv_lc = pow(B[-1], p - 2, p)
    cnt[2] += 1  # I
    while len(A) - 1 >= degB and A:
        coef = (A[-1] * inv_lc) % p
        cnt[0] += 1
        shift = len(A) - 1 - degB
        for i in range(degB + 1):
            A[shift + i] = (A[shift + i] - coef * B[i]) % p
            cnt[0] += 1
        A = poly_trim(A, p)
    return A


def poly_powmod(base, exp, modp, p, cnt):
    res = [1]
    cur = poly_mod(base, modp, p, cnt)
    while exp > 0:
        if exp & 1:
            res = poly_mod(poly_mul(res, cur, p, cnt), modp, p, cnt)
        cur = poly_mod(poly_sq(cur, p, cnt), modp, p, cnt)
        exp >>= 1
    return res


def poly_gcd(A, B, p, cnt):
    while B:
        A, B = B, poly_mod(A, B, p, cnt)
    if A:
        inv_lc = pow(A[-1], p - 2, p)
        cnt[2] += 1
        A = [(c * inv_lc) % p for c in A]
        cnt[0] += len(A)
    return A


def run_part1_divpoly_scaling():
    """Verify Theta(n^2) degree, Theta(n^2) Horner evaluation, and Omega(n^4) polynomial build on 10-14b curves."""
    n_targets = [4, 6, 8, 10, 12, 16, 20, 24]
    max_n = max(n_targets) + 1
    results = []

    for cfg in SMALL_CURVES:
        certify_curve_small(cfg)
        p, a, b, r = cfg["p"], cfg["a"], cfg["b"], cfg["r"]
        xP, yP = cfg["P"]

        # Build reduced division polynomials f_0..f_{max_n} over F_p[X] with exact op counters
        F = poly_trim([4 * b % p, 4 * a % p, 0, 4 % p], p)
        cnt_build = [0, 0, 0]  # [M, S, I]
        F2 = poly_sq(F, p, cnt_build)

        f = [None] * (max_n + 1)
        f[0] = []
        f[1] = [1]
        f[2] = [1]
        f[3] = poly_trim([(-a * a) % p, (12 * b) % p, (6 * a) % p, 0, 3 % p], p)
        f[4] = poly_trim([
            (2 * (-8 * b * b - a * a * a)) % p,
            (2 * (-4 * a * b)) % p,
            (2 * (-5 * a * a)) % p,
            (2 * (20 * b)) % p,
            (2 * (5 * a)) % p,
            0,
            2 % p,
        ], p)

        build_ops_at = {}
        for m in range(5, max_n + 1):
            if m & 1:
                k = m >> 1
                fk2 = poly_sq(f[k], p, cnt_build)
                fk3 = poly_mul(fk2, f[k], p, cnt_build)
                fkp1_2 = poly_sq(f[k + 1], p, cnt_build)
                fkp1_3 = poly_mul(fkp1_2, f[k + 1], p, cnt_build)
                t1 = poly_mul(f[k + 2], fk3, p, cnt_build)
                t2 = poly_mul(f[k - 1], fkp1_3, p, cnt_build)
                if k & 1:
                    f[m] = poly_sub(t1, poly_mul(F2, t2, p, cnt_build), p)
                else:
                    f[m] = poly_sub(poly_mul(F2, t1, p, cnt_build), t2, p)
            else:
                k = m >> 1
                fkm1_2 = poly_sq(f[k - 1], p, cnt_build)
                fkp1_2 = poly_sq(f[k + 1], p, cnt_build)
                diff = poly_sub(poly_mul(f[k + 2], fkm1_2, p, cnt_build),
                                poly_mul(f[k - 2], fkp1_2, p, cnt_build), p)
                f[m] = poly_mul(f[k], diff, p, cnt_build)
            build_ops_at[m] = list(cnt_build)

        # Evaluate E_n(X) = phi_n(X) - x_Q * psi_n^2(X) for each target n
        rows = []
        for n in n_targets:
            Q = ec_mul(n, (xP, yP), a, p)
            xQ = Q[0]
            cnt_elim = [0, 0, 0]
            # psi_n^2(X)
            fn2 = poly_sq(f[n], p, cnt_elim)
            psi_sq = fn2 if (n & 1) else poly_mul(F, fn2, p, cnt_elim)
            # psi_{n-1} * psi_{n+1}
            prod_adj = poly_mul(f[n - 1], f[n + 1], p, cnt_elim)
            if n & 1:
                prod_adj = poly_mul(F, prod_adj, p, cnt_elim)
            # phi_n = X * psi_sq - prod_adj
            X_psi_sq = [0] + psi_sq
            phi_n = poly_sub(X_psi_sq, prod_adj, p)
            # E_n(X) = phi_n - xQ * psi_sq
            xQ_psi_sq = [(xQ * c) % p for c in psi_sq]
            cnt_elim[0] += len(psi_sq)
            E_n = poly_sub(phi_n, xQ_psi_sq, p)

            deg_E = len(E_n) - 1
            assert deg_E == n * n, f"deg(E_{n}) = {deg_E} != {n*n}"
            assert E_n[-1] == 1, f"lc(E_{n}) != 1"

            # Verify E_n(xP) == 0 via Horner
            cnt_eval = [0, 0, 0]
            val_xP = poly_eval_horner(E_n, xP, p, cnt_eval)
            assert val_xP == 0, f"E_{n}(xP) != 0"

            # On 10b curve up to n=12, also execute full GCD root-isolation gcd(E_n(X), X^p - X)
            gcd_deg = None
            gcd_muls = None
            if cfg["bits"] == 10 and n <= 12:
                cnt_gcd = [0, 0, 0]
                xp_mod = poly_powmod([0, 1], p, E_n, p, cnt_gcd)
                xp_minus_x = poly_sub(xp_mod, [0, 1], p)
                g = poly_gcd(E_n, xp_minus_x, p, cnt_gcd)
                # Verify (X - xP) divides g (i.e. g(xP) == 0)
                cnt_chk = [0, 0, 0]
                assert poly_eval_horner(g, xP, p, cnt_chk) == 0
                gcd_deg = len(g) - 1
                gcd_muls = cnt_gcd[0]

            rows.append({
                "n": n,
                "deg_E_n": deg_E,
                "horner_muls": cnt_eval[0],
                "elim_muls": cnt_elim[0],
                "cumulative_build_muls": build_ops_at[n + 1][0],
                "gcd_root_factor_deg": gcd_deg,
                "gcd_root_muls": gcd_muls,
            })

        # Fit log-log slopes vs n
        log_n = [math.log(row["n"]) for row in rows]
        slope_deg = ols_slope(log_n, [math.log(row["deg_E_n"]) for row in rows])
        slope_eval = ols_slope(log_n, [math.log(row["horner_muls"]) for row in rows])
        slope_elim = ols_slope(log_n, [math.log(row["elim_muls"]) for row in rows])
        slope_build = ols_slope(log_n, [math.log(row["cumulative_build_muls"]) for row in rows])

        results.append({
            "bits": cfg["bits"],
            "p": p,
            "r": r,
            "rows": rows,
            "slope_deg_vs_n": round(slope_deg, 4),
            "slope_horner_eval_vs_n": round(slope_eval, 4),
            "slope_elim_mul_vs_n": round(slope_elim, 4),
            "slope_build_mul_vs_n": round(slope_build, 4),
        })

    return results


# ---------------------------------------------------------------------------
# Part 2: Four Real-EC Algorithms with Exact Separate (M, S, I) Accounting
# ---------------------------------------------------------------------------

def batch_inv_counted(arr, p):
    """Montgomery batch inversion returning (invs, nM, nS, nI)."""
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
    # Note: i=0 pref[0]=1 and final inv_acc update are minor overhead; exact count above reflects actual muls executed
    return res, nM, 0, nI


def jac_mixed_add_counted(X1, Y1, Z1, x2, y2, p):
    """Jacobian + Affine mixed addition (Z2 = 1): 8M + 3S."""
    Z1sq = (Z1 * Z1) % p        # S
    U2 = (x2 * Z1sq) % p        # M
    S2 = (y2 * Z1sq % p * Z1) % p  # 2M
    H = (U2 - X1) % p
    R = (S2 - Y1) % p
    H2 = (H * H) % p            # S
    H3 = (H2 * H) % p           # M
    V = (X1 * H2) % p           # M
    X3 = (R * R - H3 - 2 * V) % p  # S
    Y3 = (R * (V - X3) - Y1 * H3) % p  # 2M
    Z3 = (Z1 * H) % p           # M
    return X3, Y3, Z3, 8, 3


def jac_double_counted(X1, Y1, Z1, a, p):
    """Jacobian doubling (general a): 4M + 6S (at Z1=1: 3M + 3S)."""
    Y1sq = (Y1 * Y1) % p            # S
    S = (4 * X1 * Y1sq) % p         # M
    Z1sq = (Z1 * Z1) % p            # S
    Z1q = (Z1sq * Z1sq) % p         # S
    M = (3 * X1 * X1 + a * Z1q) % p # S + M
    X3 = (M * M - 2 * S) % p        # S
    Y1q = (Y1sq * Y1sq) % p         # S
    Y3 = (M * (S - X3) - 8 * Y1q) % p  # M
    Z3 = (2 * Y1 * Z1) % p          # M
    return X3, Y3, Z3, 4, 6


def giant_steps_jac_batched(Q, P, G, baby, m, a, p, r, batch_size=64):
    """
    Batched Jacobian giant steps Q + j*G (with G = -[2m]P) checking x in baby table.
    Returns (n_found, gM, gS, gI, giant_steps_taken).
    """
    xQ, yQ = Q
    gM = gS = gI = 0
    # Check j = 0 (Q itself)
    if xQ in baby:
        k = baby[xQ]
        if ec_mul(k, P, a, p) == Q:
            return k, gM, gS, gI, 0
        if ec_mul((r - k) % r, P, a, p) == Q:
            return (r - k) % r, gM, gS, gI, 0

    Gx, Gy = G
    X, Y, Z = xQ, yQ, 1
    max_j = (r // (2 * m)) + 2
    j = 0
    while j < max_j:
        Xs = []
        Zs = []
        js = []
        for _ in range(batch_size):
            j += 1
            if j > max_j:
                break
            # Guard against coincidence x(cur) == Gx (means cur == ±G, i.e., n = 2*j*m or 0)
            Zsq = (Z * Z) % p
            if (Gx * Zsq) % p == X:
                for cand in ((2 * j * m) % r, (r - (2 * j * m) % r) % r):
                    if ec_mul(cand, P, a, p) == Q:
                        return cand, gM, gS, gI, j
            X, Y, Z, dm, ds = jac_mixed_add_counted(X, Y, Z, Gx, Gy, p)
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
            gS += 1
            gM += 1
            if x_cur in baby:
                k = baby[x_cur]
                jj = js[idx]
                # Q - jj*(2m)P = ±k*P => Q = (jj*2m ± k)*P
                for cand in ((jj * 2 * m + k) % r, (jj * 2 * m - k) % r):
                    if ec_mul(cand, P, a, p) == Q:
                        return cand, gM, gS, gI, jj
    raise RuntimeError("Giant steps failed to find scalar")


def solve_eds_bsgs(P, Q, a, b, p, r):
    """Ward-recurrence EDS-BSGS with cached squares, Montgomery batch inversion, and x-negation symmetry."""
    xP, yP = P
    m = math.isqrt(r // 2) + 1
    bM = bS = bI = 0

    # 1. Generate W_0 .. W_{m+1} via Ward doubling with cached squares W_j^2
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
    a2 = (a * a) % p; bS += 1
    a3 = (a2 * a) % p; bM += 1
    b2 = (b * b) % p; bS += 1
    W[3] = (3 * x4 + 6 * a * x2 + 12 * b * xP - a2) % p
    W[4] = (4 * yP * (x6 + 5 * a * x4 + 20 * b * x3 - 5 * a2 * x2 - 4 * a * b * xP - 8 * b2 - a3)) % p
    bM += 10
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

    # 2. Montgomery batch inversion of W[1..m] + x([k]P) = x_P - W_{k-1}W_{k+1}/W_k^2
    invW, bm, bs, bi = batch_inv_counted(W[1:m + 1], p)
    bM += bm
    bS += bs
    bI += bi

    baby = {xP: 1}
    for k in range(2, m + 1):
        iw = invW[k - 1]
        iw2 = (iw * iw) % p
        prod = (W[k - 1] * W[k + 1]) % p
        xk = (xP - prod * iw2) % p
        bS += 1
        bM += 2
        baby[xk] = k

    # Giant step G = -[2m]P
    G_pos = ec_mul(2 * m, P, a, p)
    G = (G_pos[0], (-G_pos[1]) % p)
    bs = min(64, max(8, m // 8))
    n, gM, gS, gI, g_steps = giant_steps_jac_batched(Q, P, G, baby, m, a, p, r, batch_size=bs)
    assert ec_mul(n, P, a, p) == Q
    return {
        "n": n,
        "m": m,
        "giant_steps": g_steps,
        "baby": (bM, bS, bI),
        "giant": (gM, gS, gI),
        "total": (bM + gM, bS + gS, bI + gI),
        "peak_entries": m,
    }


def solve_jac_bsgs(P, Q, a, b, p, r):
    """Jacobian mixed-add BSGS with Montgomery batch inversion and identical x-negation symmetry."""
    xP, yP = P
    m = math.isqrt(r // 2) + 1
    bM = bS = bI = 0

    Xs = [0] * (m + 1)
    Zs = [0] * (m + 1)
    X, Y, Z = xP, yP, 1
    Xs[1], Zs[1] = X, Z
    if m >= 2:
        X, Y, Z, dm, ds = jac_double_counted(X, Y, Z, a, p)
        bM += dm; bS += ds
        Xs[2], Zs[2] = X, Z
    for k in range(3, m + 1):
        X, Y, Z, dm, ds = jac_mixed_add_counted(X, Y, Z, xP, yP, p)
        bM += dm; bS += ds
        Xs[k], Zs[k] = X, Z

    invZ, bm, bs, bi = batch_inv_counted(Zs[1:m + 1], p)
    bM += bm; bS += bs; bI += bi

    baby = {}
    for k in range(1, m + 1):
        iz = invZ[k - 1]
        iz2 = (iz * iz) % p
        xk = (Xs[k] * iz2) % p
        bS += 1; bM += 1
        baby[xk] = k

    G_pos = ec_mul(2 * m, P, a, p)
    G = (G_pos[0], (-G_pos[1]) % p)
    bs = min(64, max(8, m // 8))
    n, gM, gS, gI, g_steps = giant_steps_jac_batched(Q, P, G, baby, m, a, p, r, batch_size=bs)
    assert ec_mul(n, P, a, p) == Q
    return {
        "n": n,
        "m": m,
        "giant_steps": g_steps,
        "baby": (bM, bS, bI),
        "giant": (gM, gS, gI),
        "total": (bM + gM, bS + gS, bI + gI),
        "peak_entries": m,
    }


def affine_add_counted(P1, P2, a, p):
    """Affine EC addition/doubling returning (R, dM, dS, dI)."""
    if P1 is None:
        return P2, 0, 0, 0
    if P2 is None:
        return P1, 0, 0, 0
    x1, y1 = P1
    x2, y2 = P2
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None, 0, 0, 0
        num = (3 * x1 * x1 + a) % p
        den = (2 * y1) % p
        inv = pow(den, p - 2, p)
        lam = (num * inv) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3), 2, 2, 1
    else:
        inv = pow((x2 - x1) % p, p - 2, p)
        lam = ((y2 - y1) * inv) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3), 2, 1, 1


def solve_affine_bsgs(P, Q, a, b, p, r):
    """Unbatched affine BSGS with identical x-negation symmetry (1 inversion per step)."""
    m = math.isqrt(r // 2) + 1
    bM = bS = bI = 0
    baby = {}
    cur = P
    for k in range(1, m + 1):
        baby[cur[0]] = k
        if k < m:
            cur, dm, ds, di = affine_add_counted(cur, P, a, p)
            bM += dm; bS += ds; bI += di

    G_pos = ec_mul(2 * m, P, a, p)
    G = (G_pos[0], (-G_pos[1]) % p)
    gM = gS = gI = 0
    cur = Q
    max_j = (r // (2 * m)) + 2
    for j in range(max_j + 1):
        if cur is None:
            cand = (j * 2 * m) % r
            if ec_mul(cand, P, a, p) == Q:
                return {
                    "n": cand, "m": m, "giant_steps": j,
                    "baby": (bM, bS, bI), "giant": (gM, gS, gI),
                    "total": (bM + gM, bS + gS, bI + gI), "peak_entries": m,
                }
        elif cur[0] in baby:
            k = baby[cur[0]]
            for cand in ((j * 2 * m + k) % r, (j * 2 * m - k) % r):
                if ec_mul(cand, P, a, p) == Q:
                    return {
                        "n": cand, "m": m, "giant_steps": j,
                        "baby": (bM, bS, bI), "giant": (gM, gS, gI),
                        "total": (bM + gM, bS + gS, bI + gI), "peak_entries": m,
                    }
        cur, dm, ds, di = affine_add_counted(cur, G, a, p)
        gM += dm; gS += ds; gI += di
    raise RuntimeError("Affine BSGS failed")


def solve_pollard_rho(P, Q, a, b, p, r, seed=1):
    """
    Real-EC O(1)-memory Pollard rho using Brent's cycle-finding and a 32-partition r-adding walk.
    """
    K_PART = 32
    # Deterministic partition table R_s = a_s*P + b_s*Q (32 entries = O(1) memory)
    st = (seed * 2654435761 + r) & 0x7FFFFFFF
    walk_pts = []
    walk_a = []
    walk_b = []
    for _ in range(K_PART):
        st = (1103515245 * st + 12345) & 0x7FFFFFFF
        ai = 1 + (st % (r - 1))
        st = (1103515245 * st + 12345) & 0x7FFFFFFF
        bi = 1 + (st % (r - 1))
        Ri = ec_add(ec_mul(ai, P, a, p), ec_mul(bi, Q, a, p), a, p)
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
        X = ec_add(ec_mul(a0, P, a, p), ec_mul(b0, Q, a, p), a, p)
        ax, bx = a0, b0

        # Brent cycle detection (1 step per iteration vs 3 for Floyd!)
        power = 1
        lam = 1
        tort_X, tort_a, tort_b = X, ax, bx

        while True:
            idx = 0 if X is None else (X[0] & 31)
            X, dm, ds, di = affine_add_counted(X, walk_pts[idx], a, p)
            tM += dm; tS += ds; tI += di
            ax = (ax + walk_a[idx]) % r
            bx = (bx + walk_b[idx]) % r
            steps += 1

            if X == tort_X:
                db = (bx - tort_b) % r
                if db != 0:
                    n = ((tort_a - ax) * pow(db, r - 2, r)) % r
                    assert ec_mul(n, P, a, p) == Q
                    return {
                        "n": n,
                        "steps": steps,
                        "total": (tM, tS, tI),
                        "peak_entries": K_PART + 2,
                    }
                break
            if lam == power:
                tort_X, tort_a, tort_b = X, ax, bx
                power <<= 1
                lam = 0
            lam += 1
    raise RuntimeError("Pollard rho did not converge")


def mul_equiv(ops, rho):
    return ops[0] + ops[1] + rho * ops[2]


def run_part2_calibration():
    curve_summaries = []
    for cfg in CALIB_CURVES:
        certify_curve_hasse(cfg)
        bits, p, a, b, r = cfg["bits"], cfg["p"], cfg["a"], cfg["b"], cfg["r"]
        P = tuple(cfg["P"])
        sqrt_r = math.sqrt(r)

        # Deterministic target scalars spread across [1, r-1]
        st = (bits * 1000003 + r) & 0x7FFFFFFF
        scalars = []
        for _ in range(NUM_INSTANCES):
            st = (1103515245 * st + 12345) & 0x7FFFFFFF
            frac = (st + 0.5) / 0x80000000
            n_i = max(2, min(r - 2, int(frac * r)))
            scalars.append(n_i)

        algos = {
            "eds_bsgs": [],
            "jac_bsgs": [],
            "affine_bsgs": [],
            "pollard_rho": [],
        }
        for idx, n_true in enumerate(scalars):
            Q = ec_mul(n_true, P, a, p)
            r_eds = solve_eds_bsgs(P, Q, a, b, p, r)
            r_jac = solve_jac_bsgs(P, Q, a, b, p, r)
            r_aff = solve_affine_bsgs(P, Q, a, b, p, r)
            r_rho = solve_pollard_rho(P, Q, a, b, p, r, seed=idx + 1)
            assert r_eds["n"] == n_true
            assert r_jac["n"] == n_true
            assert r_aff["n"] == n_true
            assert r_rho["n"] == n_true
            algos["eds_bsgs"].append(r_eds)
            algos["jac_bsgs"].append(r_jac)
            algos["affine_bsgs"].append(r_aff)
            algos["pollard_rho"].append(r_rho)

        agg = {}
        for name, runs in algos.items():
            avg_M = sum(x["total"][0] for x in runs) / NUM_INSTANCES
            avg_S = sum(x["total"][1] for x in runs) / NUM_INSTANCES
            avg_I = sum(x["total"][2] for x in runs) / NUM_INSTANCES
            me10 = avg_M + avg_S + 10.0 * avg_I
            me30 = avg_M + avg_S + 30.0 * avg_I
            entry = {
                "avg_M": round(avg_M, 2),
                "avg_S": round(avg_S, 2),
                "avg_I": round(avg_I, 2),
                "mul_equiv_rho10": round(me10, 2),
                "mul_equiv_rho30": round(me30, 2),
                "mul_equiv_rho10_per_sqrt_r": round(me10 / sqrt_r, 4),
                "mul_equiv_rho30_per_sqrt_r": round(me30 / sqrt_r, 4),
                "peak_entries": runs[0]["peak_entries"],
            }
            if name != "pollard_rho":
                bM = runs[0]["baby"][0]
                bS = runs[0]["baby"][1]
                bI = runs[0]["baby"][2]
                m = runs[0]["m"]
                entry["baby_m"] = m
                entry["baby_M"] = bM
                entry["baby_S"] = bS
                entry["baby_I"] = bI
                entry["baby_mul_equiv_rho10_per_step"] = round((bM + bS + 10 * bI) / m, 4)
                entry["avg_giant_steps"] = round(sum(x["giant_steps"] for x in runs) / NUM_INSTANCES, 2)
            else:
                entry["avg_walk_steps"] = round(sum(x["steps"] for x in runs) / NUM_INSTANCES, 2)
                entry["walk_steps_per_sqrt_r"] = round(entry["avg_walk_steps"] / sqrt_r, 4)
            agg[name] = entry

        # Direct baby-step and total speedup ratios: Jacobian-BSGS / EDS-BSGS
        baby_speedup_rho10 = (
            agg["jac_bsgs"]["baby_mul_equiv_rho10_per_step"]
            / agg["eds_bsgs"]["baby_mul_equiv_rho10_per_step"]
        )
        total_speedup_rho10 = (
            agg["jac_bsgs"]["mul_equiv_rho10"] / agg["eds_bsgs"]["mul_equiv_rho10"]
        )

        curve_summaries.append({
            "bits": bits,
            "p": p,
            "a": a,
            "b": b,
            "r": r,
            "sqrt_r": round(sqrt_r, 4),
            "P": list(P),
            "instances_verified": NUM_INSTANCES,
            "algorithms": agg,
            "jac_over_eds_baby_ratio_rho10": round(baby_speedup_rho10, 4),
            "jac_over_eds_total_ratio_rho10": round(total_speedup_rho10, 4),
        })

    # Fit log-log scaling exponents vs r across all 5 bit sizes (16..28 bits)
    log_r = [math.log(c["r"]) for c in curve_summaries]
    scaling_fits = {}
    for name in ("eds_bsgs", "jac_bsgs", "affine_bsgs", "pollard_rho"):
        s10 = ols_slope(log_r, [math.log(c["algorithms"][name]["mul_equiv_rho10"]) for c in curve_summaries])
        s30 = ols_slope(log_r, [math.log(c["algorithms"][name]["mul_equiv_rho30"]) for c in curve_summaries])
        scaling_fits[name] = {
            "log_log_exponent_vs_r_rho10": round(s10, 4),
            "log_log_exponent_vs_r_rho30": round(s30, 4),
        }

    return curve_summaries, scaling_fits


def main():
    t0 = time.time()
    part1 = run_part1_divpoly_scaling()
    t1 = time.time()
    part2_curves, scaling_fits = run_part2_calibration()
    t2 = time.time()

    lean_path = os.path.join(HERE, "EDSCostCalibration.lean")
    lean_sha256 = None
    if os.path.exists(lean_path):
        with open(lean_path, "rb") as f:
            lean_sha256 = hashlib.sha256(f.read()).hexdigest()

    c28 = part2_curves[-1]
    out = {
        "task": "T-1162",
        "branch": "R23.3",
        "lean_file": "EDSCostCalibration.lean",
        "lean_sha256": lean_sha256,
        "small_curves_certified": len(part1),
        "calib_curves_certified": len(part2_curves),
        "calib_bits": [c["bits"] for c in part2_curves],
        "instances_per_curve": NUM_INSTANCES,
        "total_ecdlp_runs_verified": len(part2_curves) * NUM_INSTANCES * 4,
        "part1_slope_deg_vs_n": part1[0]["slope_deg_vs_n"],
        "part1_slope_horner_vs_n": part1[0]["slope_horner_eval_vs_n"],
        "part1_10b_slope_build_vs_n": part1[0]["slope_build_mul_vs_n"],
        "scaling_fits": scaling_fits,
        "c28_eds_baby_ops_per_step_rho10": c28["algorithms"]["eds_bsgs"]["baby_mul_equiv_rho10_per_step"],
        "c28_jac_baby_ops_per_step_rho10": c28["algorithms"]["jac_bsgs"]["baby_mul_equiv_rho10_per_step"],
        "c28_jac_over_eds_baby_ratio_rho10": c28["jac_over_eds_baby_ratio_rho10"],
        "c28_eds_peak_entries": c28["algorithms"]["eds_bsgs"]["peak_entries"],
        "c28_rho_peak_entries": c28["algorithms"]["pollard_rho"]["peak_entries"],
        "part1_divpoly_scaling": part1,
        "part2_real_ec_calibration": part2_curves,
    }

    json_path = os.path.join(HERE, "t1162_results.json")
    if "--write" in sys.argv:
        with open(json_path, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"Wrote {json_path} (part1={t1-t0:.2f}s, part2={t2-t1:.2f}s, total={t2-t0:.2f}s)")
    else:
        if os.path.exists(json_path):
            with open(json_path, "r", encoding="utf-8") as f:
                saved = json.load(f)
            assert saved == out, "Recomputed JSON does NOT match saved t1162_results.json!"
            print(f"Verified verbatim match with saved t1162_results.json in {t2-t0:.2f}s!")

    summary_keys = {
        "task": out["task"],
        "small_curves_certified": out["small_curves_certified"],
        "calib_curves_certified": out["calib_curves_certified"],
        "calib_bits": out["calib_bits"],
        "total_ecdlp_runs_verified": out["total_ecdlp_runs_verified"],
        "part1_slope_deg_vs_n": out["part1_slope_deg_vs_n"],
        "part1_slope_horner_vs_n": out["part1_slope_horner_vs_n"],
        "eds_bsgs_exp_rho10": scaling_fits["eds_bsgs"]["log_log_exponent_vs_r_rho10"],
        "jac_bsgs_exp_rho10": scaling_fits["jac_bsgs"]["log_log_exponent_vs_r_rho10"],
        "affine_bsgs_exp_rho10": scaling_fits["affine_bsgs"]["log_log_exponent_vs_r_rho10"],
        "pollard_rho_exp_rho10": scaling_fits["pollard_rho"]["log_log_exponent_vs_r_rho10"],
        "c28_eds_baby_ops_per_step_rho10": out["c28_eds_baby_ops_per_step_rho10"],
        "c28_jac_baby_ops_per_step_rho10": out["c28_jac_baby_ops_per_step_rho10"],
        "c28_jac_over_eds_baby_ratio_rho10": out["c28_jac_over_eds_baby_ratio_rho10"],
        "c28_eds_peak_entries": out["c28_eds_peak_entries"],
        "c28_rho_peak_entries": out["c28_rho_peak_entries"],
    }
    print(json.dumps(summary_keys, sort_keys=True))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
T-1164 (R16.2): Certified pseudo-Mersenne j = 0 census of u = x^3 division-polynomial compression,
Eisenstein multiplication polynomials (phi_alpha, psi_alpha^2), and Stange's 2D Eisenstein
Elliptic Nets W(u, v) = Psi_{u + v*omega}(P) mod p across 5 curves spanning 10-18 bits.

Pure Python 3 stdlib (< 25 s locally, < 60 s in sandbox).
"""

import cmath
import hashlib
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

# 5 unconditionally certified prime-order j = 0 curves over pseudo-Mersenne primes p = 2^k - c == 1 (mod 3)
CURVES = [
    {"k": 10, "c": 3,   "p": 1021,   "b": 10, "r": 1069,   "beta": 652,   "lam": 982,   "P": [1, 197]},
    {"k": 12, "c": 3,   "p": 4093,   "b": 2,  "r": 3967,   "beta": 902,   "lam": 3078,  "P": [1, 64]},
    {"k": 14, "c": 3,   "p": 16381,  "b": 11, "r": 16633,  "beta": 3393,  "lam": 12622, "P": [1, 256]},
    {"k": 16, "c": 15,  "p": 65521,  "b": 17, "r": 65353,  "beta": 16673, "lam": 64181, "P": [1, 1086]},
    {"k": 18, "c": 117, "p": 262027, "b": 2,  "r": 263047, "beta": 73542, "lam": 50754, "P": [2, 24324]},
]

EISENSTEIN_TEST_ALPHAS = [(2, 1), (1, -1), (3, 1), (2, -1), (3, 2), (4, 1), (3, -2), (5, 2)]


# ---------------------------------------------------------------------------
# Exact certification & arithmetic helpers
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
    total = 1
    for x in range(p):
        total += nr[(x * x * x + b) % p]
    return total


def legendre_table(p):
    L = [-1] * p
    L[0] = 0
    for y in range(1, (p + 1) // 2):
        L[(y * y) % p] = 1
    return L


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


def batch_inv(arr, p):
    n = len(arr)
    if n == 0:
        return []
    pref = [1] * (n + 1)
    acc = 1
    for i, v in enumerate(arr):
        acc = (acc * v) % p
        pref[i + 1] = acc
    inv_acc = pow(acc, p - 2, p)
    res = [0] * n
    for i in range(n - 1, -1, -1):
        res[i] = (inv_acc * pref[i]) % p
        inv_acc = (inv_acc * arr[i]) % p
    return res


def all_x_coords_j0(p, xP, yP, r):
    """Compute x([n]P) for all 1 <= n < r in O(r) via Jacobian mixed addition (a = 0) + batch inv."""
    Xs = [0] * r
    Zs = [0] * r
    X, Y, Z = xP, yP, 1
    Xs[1], Zs[1] = X, Z
    # [2]P (a = 0)
    Y2 = (Y * Y) % p
    S = (4 * X * Y2) % p
    M = (3 * X * X) % p
    X2 = (M * M - 2 * S) % p
    Y2n = (M * (S - X2) - 8 * Y2 * Y2) % p
    Z2 = (2 * Y) % p
    X, Y, Z = X2, Y2n, Z2
    Xs[2], Zs[2] = X, Z
    for n in range(3, r):
        Zsq = (Z * Z) % p
        U2 = (xP * Zsq) % p
        S2 = (yP * Zsq % p * Z) % p
        H = (U2 - X) % p
        R = (S2 - Y) % p
        H2 = (H * H) % p
        H3 = (H2 * H) % p
        V = (X * H2) % p
        X = (R * R - H3 - 2 * V) % p
        Y = (R * (V - X) - Y * H3) % p
        Z = (Z * H) % p
        Xs[n], Zs[n] = X, Z
    invZ = batch_inv(Zs[1:r], p)
    x_by_n = [0] * r
    for n in range(1, r):
        iz = invZ[n - 1]
        x_by_n[n] = (Xs[n] * iz * iz) % p
    # Check [r-1]P has x = xP
    assert x_by_n[r - 1] == xP
    return x_by_n


# ---------------------------------------------------------------------------
# Polynomial arithmetic mod p for Part 1 (u = x^3 f_n and Eisenstein phi_alpha, psi_alpha^2)
# ---------------------------------------------------------------------------

def ptrim(A, p):
    A = [c % p for c in A]
    while A and A[-1] == 0:
        A.pop()
    return A


def padd(A, B, p):
    n = max(len(A), len(B))
    out = [0] * n
    for i, c in enumerate(A):
        out[i] = (out[i] + c) % p
    for i, c in enumerate(B):
        out[i] = (out[i] + c) % p
    return ptrim(out, p)


def psub(A, B, p):
    n = max(len(A), len(B))
    out = [0] * n
    for i, c in enumerate(A):
        out[i] = (out[i] + c) % p
    for i, c in enumerate(B):
        out[i] = (out[i] - c) % p
    return ptrim(out, p)


def pmul(A, B, p):
    if not A or not B:
        return []
    out = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                if bj:
                    out[i + j] = (out[i + j] + ai * bj) % p
    return ptrim(out, p)


def pscale(A, s, p):
    s %= p
    if s == 0:
        return []
    return ptrim([(c * s) % p for c in A], p)


def pdivmod(A, B, p):
    A = list(A)
    dB = len(B) - 1
    inv = pow(B[-1], p - 2, p)
    Q = [0] * max(0, len(A) - dB)
    while len(A) - 1 >= dB and A:
        c = (A[-1] * inv) % p
        sh = len(A) - 1 - dB
        Q[sh] = c
        for i in range(dB + 1):
            A[sh + i] = (A[sh + i] - c * B[i]) % p
        A = ptrim(A, p)
    return ptrim(Q, p), A


def pgcd(A, B, p):
    while B:
        A, B = B, pdivmod(A, B, p)[1]
    if A:
        A = pscale(A, pow(A[-1], p - 2, p), p)
    return A


def peval(A, x, p):
    acc = 0
    for c in reversed(A):
        acc = (acc * x + c) % p
    return acc


def verify_a0_fpoly_and_eisenstein(p, b, r, beta, lam, xP, yP, k_bits):
    """
    1. Build reduced f_1..f_12 over F_p[X] (a = 0), verify Mod3Sparse and measure coeff Hamming weight.
    2. Build exact Eisenstein multiplication polynomials (phi_alpha, psi_alpha^2) for 8 alphas,
       verifying deg = N(alpha), Mod3Sparse, lc(psi^2) = (u + v*beta)^2, and x([alpha]P).
    """
    F = ptrim([4 * b % p, 0, 0, 4 % p], p)
    F2 = pmul(F, F, p)
    f = [None] * 13
    f[0] = []
    f[1] = [1]
    f[2] = [1]
    f[3] = ptrim([0, (12 * b) % p, 0, 0, 3 % p], p)
    f[4] = ptrim([(-16 * b * b) % p, 0, 0, (40 * b) % p, 0, 0, 2 % p], p)
    for m in range(5, 13):
        if m & 1:
            k = m >> 1
            fk3 = pmul(pmul(f[k], f[k], p), f[k], p)
            fkp1_3 = pmul(pmul(f[k + 1], f[k + 1], p), f[k + 1], p)
            t1 = pmul(f[k + 2], fk3, p)
            t2 = pmul(f[k - 1], fkp1_3, p)
            f[m] = psub(t1, pmul(F2, t2, p), p) if (k & 1) else psub(pmul(F2, t1, p), t2, p)
        else:
            k = m >> 1
            diff = psub(pmul(f[k + 2], pmul(f[k - 1], f[k - 1], p), p),
                        pmul(f[k - 2], pmul(f[k + 1], f[k + 1], p), p), p)
            f[m] = pmul(f[k], diff, p)

    # Verify Mod3Sparse & compute bit-density of nonzero-slot coefficients of f_3..f_12
    slot_coeffs = []
    for n in range(1, 13):
        deg_f = len(f[n]) - 1
        exp_deg = (2 * (n // 2) * (n // 2 + 1)) if (n & 1) else (2 * (n // 2) ** 2 - 2)
        assert deg_f == exp_deg
        nz = [d for d, c in enumerate(f[n]) if c != 0]
        assert all(d % 3 == deg_f % 3 for d in nz)
        assert len(nz) <= deg_f // 3 + 1
        if n >= 3:
            for d in range(deg_f % 3, deg_f + 1, 3):
                slot_coeffs.append(f[n][d])
    coeff_bit_density = sum(c.bit_count() for c in slot_coeffs) / (len(slot_coeffs) * k_bits)

    # Rational EC arithmetic over F_p(X)[Y]/(Y^2 - (X^3 + b)) for Eisenstein alpha = u + v*phi
    curve_y2 = ptrim([b % p, 0, 0, 1], p)

    def rred(N, D):
        g = pgcd(N, D, p)
        if len(g) > 1:
            N = pdivmod(N, g, p)[0]
            D = pdivmod(D, g, p)[0]
        inv = pow(D[-1], p - 2, p)
        return pscale(N, inv, p), pscale(D, inv, p)

    def radd(x, y):
        return rred(padd(pmul(x[0], y[1], p), pmul(y[0], x[1], p), p), pmul(x[1], y[1], p))

    def rsub(x, y):
        return rred(psub(pmul(x[0], y[1], p), pmul(y[0], x[1], p), p), pmul(x[1], y[1], p))

    def rmul(x, y):
        return rred(pmul(x[0], y[0], p), pmul(x[1], y[1], p))

    def rdiv(x, y):
        return rred(pmul(x[0], y[1], p), pmul(x[1], y[0], p))

    def ec_radd(P1, P2):
        if P1 is None:
            return P2
        if P2 is None:
            return P1
        x1, y1 = P1
        x2, y2 = P2
        if x1 == x2:
            if y1[0] == pscale(y2[0], p - 1, p) and y1[1] == y2[1]:
                return None
            x1sq = rmul(x1, x1)
            lam_r = rdiv((pscale(x1sq[0], 3, p), x1sq[1]),
                         rmul((pscale(y1[0], 2, p), y1[1]), (curve_y2, [1])))
        else:
            lam_r = rdiv(rsub(y2, y1), rsub(x2, x1))
        lam2 = rmul(rmul(lam_r, lam_r), (curve_y2, [1]))
        x3 = rsub(rsub(lam2, x1), x2)
        y3 = rsub(rmul(lam_r, rsub(x1, x3)), y1)
        return (x3, y3)

    def ec_rneg(P1):
        if P1 is None:
            return None
        return (P1[0], (pscale(P1[1][0], p - 1, p), P1[1][1]))

    def ec_rmul(n_sc, P1):
        if n_sc == 0:
            return None
        if n_sc < 0:
            return ec_rmul(-n_sc, ec_rneg(P1))
        R = None
        Q = P1
        while n_sc > 0:
            if n_sc & 1:
                R = ec_radd(R, Q)
            Q = ec_radd(Q, Q)
            n_sc >>= 1
        return R

    def ec_rphi(P1):
        if P1 is None:
            return None
        return ((pscale(P1[0][0], beta, p), P1[0][1]), P1[1])

    P_gen = (([0, 1], [1]), ([1], [1]))
    # Cache [k]P_gen for k in -2..5
    mult_cache = {k: ec_rmul(k, P_gen) for k in (-2, -1, 1, 2, 3, 4, 5)}

    eis_checks = []
    for (u, v) in EISENSTEIN_TEST_ALPHAS:
        N_a = u * u - u * v + v * v
        Pa = ec_radd(mult_cache[u], ec_rphi(mult_cache[v]))
        phi_a, psi2_a = Pa[0]
        inv_lc = pow(phi_a[-1], p - 2, p)
        phi_a = pscale(phi_a, inv_lc, p)
        psi2_a = pscale(psi2_a, inv_lc, p)
        deg_phi = len(phi_a) - 1
        deg_psi2 = len(psi2_a) - 1
        exp_lc_psi2 = pow((u + v * beta) % p, 2, p)
        assert deg_phi == N_a and deg_psi2 == N_a - 1
        assert phi_a[-1] == 1 and psi2_a[-1] == exp_lc_psi2
        nz_phi = [d for d, c in enumerate(phi_a) if c != 0]
        nz_psi = [d for d, c in enumerate(psi2_a) if c != 0]
        assert all(d % 3 == deg_phi % 3 for d in nz_phi)
        assert all(d % 3 == deg_psi2 % 3 for d in nz_psi)
        Q = ec_mul_j0((u + v * lam) % r, (xP, yP), p)
        x_rat = (peval(phi_a, xP, p) * pow(peval(psi2_a, xP, p), p - 2, p)) % p
        assert Q[0] == x_rat
        eis_checks.append({
            "alpha": [u, v],
            "norm": N_a,
            "deg_phi": deg_phi,
            "nnz_phi": len(nz_phi),
            "deg_psi_sq": deg_psi2,
            "nnz_psi_sq": len(nz_psi),
        })

    return {
        "f_n12_deg": len(f[12]) - 1,
        "f_n12_nnz": sum(1 for c in f[12] if c != 0),
        "f_mod3_sparse_all_1_to_12": True,
        "f_nonzero_slot_bit_density": round(coeff_bit_density, 4),
        "eisenstein_alphas_verified": len(eis_checks),
        "eisenstein_details": eis_checks,
    }


# ---------------------------------------------------------------------------
# Part 2: Reduced L_GLV basis & Montgomery-batched 2D Eisenstein Elliptic Net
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
    # Choose canonical G_6 representative with a1 > 0, b1 >= 0 (or minimal |b1|)
    best = v1
    cur = v1
    for _ in range(6):
        if cur[0] > 0 and cur[1] >= 0:
            best = cur
            break
        cur = (-cur[1], cur[0] - cur[1])
        if cur[0] < 0 and (-cur[0]) > 0 and (-cur[1]) >= 0:
            best = (-cur[0], -cur[1])
            break
    v1 = best
    v2 = (-v1[1], v1[0] - v1[1])
    det = v1[0] * v2[1] - v1[1] * v2[0]
    assert eis_norm(v1) == r and eis_norm(v2) == r and det == r
    assert (v1[0] + v1[1] * lam) % r == 0 and (v2[0] + v2[1] * lam) % r == 0
    return v1, v2


def compute_1d_eds_j0(p, b, xP, yP, max_n):
    W = [0] * (max_n + 1)
    W[1] = 1
    W[2] = (2 * yP) % p
    x2 = (xP * xP) % p
    x3 = (x2 * xP) % p
    x4 = (x2 * x2) % p
    x6 = (x4 * x2) % p
    W[3] = (3 * x4 + 12 * b * xP) % p
    W[4] = (4 * yP * (x6 + 20 * b * x3 - 8 * b * b)) % p
    inv2 = pow(W[2], p - 2, p)
    for m in range(5, max_n + 1):
        if m & 1:
            k = m >> 1
            wk = W[k]
            wkp1 = W[k + 1]
            W[m] = (W[k + 2] * wk * wk * wk - W[k - 1] * wkp1 * wkp1 * wkp1) % p
        else:
            k = m >> 1
            wkm1 = W[k - 1]
            wkp1 = W[k + 1]
            W[m] = (W[k] * (W[k + 2] * wkm1 * wkm1 - W[k - 2] * wkp1 * wkp1) % p * inv2) % p
    return W


def build_2d_net_box(p, b, beta, xP, yP, U_max, V_max):
    """
    Build Stange's 2D Eisenstein Elliptic Net Psi(u, v) mod p on |u| <= U_max, |v| <= V_max
    using Montgomery batch inversion per row (O(U_max * V_max) field muls, ~V_max inversions).
    Returns dict-like 2D array (rows[v + V_max][u + H], offset H).
    """
    H = U_max + V_max + 4
    W1 = compute_1d_eds_j0(p, b, xP, yP, H + 4)
    width = 2 * H + 1
    # Store rows[v] for v in -V_max .. V_max (indexed by v + V_max)
    rows = [None] * (2 * V_max + 1)

    # Row v = 0
    r0 = [0] * width
    for u in range(-H, H + 1):
        r0[u + H] = W1[u] if u >= 0 else (-W1[-u]) % p
    rows[V_max] = r0

    # Row v = 1
    r1 = [0] * width
    b2 = (beta * beta) % p
    r1[-1 + H] = ((beta - 1) * xP) % p
    r1[0 + H] = beta
    r1[1 + H] = (-b2) % p
    r1[2 + H] = (b2 * r1[-1 + H]) % p
    W2sq = (W1[2] * W1[2]) % p
    W3 = W1[3]
    rhs_m2 = (r1[1 + H] * r1[-1 + H] % p * W2sq - W3 * r1[0 + H] % p * r1[0 + H]) % p
    r1[-2 + H] = (rhs_m2 * pow(r1[2 + H], p - 2, p)) % p
    for u in range(1, H - 2):
        rhs = (r1[u + 1 + H] * r1[u - 1 + H] % p * W2sq - W3 * r1[u + H] % p * r1[u + H]) % p
        r1[u + 2 + H] = (rhs * pow(r1[u - 2 + H], p - 2, p)) % p
    for u in range(-1, -(H - 2), -1):
        rhs = (r1[u + 1 + H] * r1[u - 1 + H] % p * W2sq - W3 * r1[u + H] % p * r1[u + H]) % p
        r1[u - 2 + H] = (rhs * pow(r1[u + 2 + H], p - 2, p)) % p
    rows[V_max + 1] = r1

    # Row v = -1 by odd symmetry Psi(u, -1) = -Psi(-u, 1)
    rm1 = [0] * width
    for u in range(-(H - 1), H):
        rm1[u + H] = (-r1[-u + H]) % p
    rows[V_max - 1] = rm1

    c11 = (r1[1 + H] * r1[-1 + H]) % p

    # Advance rows v = 1 .. V_max - 1 using Montgomery batch inversion of nonzero entries in row v-1
    for v in range(1, V_max):
        prev_row = rows[V_max + v - 1]
        cur_row = rows[V_max + v]
        next_row = [0] * width
        lo = -(H - 2) + v
        hi = (H - 1) - v
        nz_u = []
        nz_vals = []
        zero_u = []
        for u in range(lo, hi):
            val = prev_row[u + H]
            if val != 0:
                nz_u.append(u)
                nz_vals.append(val)
            else:
                zero_u.append(u)
        invs = batch_inv(nz_vals, p)
        for idx, u in enumerate(nz_u):
            uh = u + H
            cu = cur_row[uh]
            rhs = (b2 * cur_row[uh + 1] % p * cur_row[uh - 1] - c11 * cu % p * cu) % p
            next_row[uh] = (rhs * invs[idx]) % p
        # Fill any lattice-zero shadow points in next_row using horizontal Ward step
        for u in zero_u:
            uh = u + H
            if u - 4 >= lo and next_row[uh - 4] != 0:
                rhs = (next_row[uh - 1] * next_row[uh - 3] % p * W2sq
                       - W3 * next_row[uh - 2] % p * next_row[uh - 2]) % p
                next_row[uh] = (rhs * pow(next_row[uh - 4], p - 2, p)) % p
            else:
                rhs = (next_row[uh + 1] * next_row[uh + 3] % p * W2sq
                       - W3 * next_row[uh + 2] % p * next_row[uh + 2]) % p
                next_row[uh] = (rhs * pow(next_row[uh + 4], p - 2, p)) % p
        rows[V_max + v + 1] = next_row
        # Odd symmetry for row -(v + 1)
        neg_row = [0] * width
        for u in range(lo, hi):
            neg_row[-u + H] = (-next_row[u + H]) % p
        rows[V_max - (v + 1)] = neg_row

    return rows, H, V_max, W1


# ---------------------------------------------------------------------------
# Statistics: MI, chi2, 1D/2D FFT
# ---------------------------------------------------------------------------

def mi_and_chi2(obs_vals, target_vals, n_obs, n_tgt):
    N = len(obs_vals)
    counts = [[0] * n_tgt for _ in range(n_obs)]
    row = [0] * n_obs
    col = [0] * n_tgt
    for o, t in zip(obs_vals, target_vals):
        counts[o][t] += 1
        row[o] += 1
        col[t] += 1
    mi = 0.0
    chi2 = 0.0
    for i in range(n_obs):
        for j in range(n_tgt):
            c = counts[i][j]
            exp = (row[i] * col[j]) / N
            if exp > 0.0:
                chi2 += (c - exp) * (c - exp) / exp
            if c > 0:
                mi += (c / N) * math.log2((c * N) / (row[i] * col[j]))
    return {"mi_bits": round(mi, 8), "chi2": round(chi2, 4), "df": (n_obs - 1) * (n_tgt - 1)}


def fft_radix2(a, invert=False):
    n = len(a)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    while length <= n:
        ang = 2.0 * math.pi / length * (1 if invert else -1)
        wlen = complex(math.cos(ang), math.sin(ang))
        half = length >> 1
        for i in range(0, n, length):
            w = 1.0 + 0.0j
            for k in range(half):
                u = a[i + k]
                v = a[i + k + half] * w
                a[i + k] = u + v
                a[i + k + half] = u - v
                w *= wlen
        length <<= 1
    if invert:
        inv_n = 1.0 / n
        for i in range(n):
            a[i] *= inv_n
    return a


def fourier_1d_radix2_max(sig):
    M = 1
    while (M << 1) <= len(sig):
        M <<= 1
    arr = [complex(sig[i], 0.0) for i in range(M)]
    X = fft_radix2(arr, False)
    max_amp = max(abs(X[j]) for j in range(1, M))
    return {
        "N": M,
        "max_amp": round(max_amp, 4),
        "norm_sqrt_NlogN": round(max_amp / math.sqrt(M * math.log(M)), 4),
    }


def fourier_2d_radix2_max(grid):
    """Exact 2D radix-2 FFT on an M x M grid of floats."""
    M = len(grid)
    mat = [[complex(v, 0.0) for v in row] for row in grid]
    for r_idx in range(M):
        fft_radix2(mat[r_idx], False)
    for c_idx in range(M):
        col = [mat[r_idx][c_idx] for r_idx in range(M)]
        fft_radix2(col, False)
        for r_idx in range(M):
            mat[r_idx][c_idx] = col[r_idx]
    max_amp = 0.0
    for i in range(M):
        for j in range(M):
            if i == 0 and j == 0:
                continue
            amp = abs(mat[i][j])
            if amp > max_amp:
                max_amp = amp
    N2 = M * M
    return {
        "grid_M": M,
        "N_2d": N2,
        "max_amp": round(max_amp, 4),
        "norm_sqrt_NlogN": round(max_amp / math.sqrt(N2 * math.log(N2)), 4),
    }


# ---------------------------------------------------------------------------
# Full per-curve analysis
# ---------------------------------------------------------------------------

def analyze_curve(cfg):
    k_bits = cfg["k"]
    c_pm = cfg["c"]
    p = cfg["p"]
    b = cfg["b"]
    r_exp = cfg["r"]
    beta = cfg["beta"]
    lam = cfg["lam"]
    xP, yP = cfg["P"]

    # 1. Unconditional curve certification
    assert p == (1 << k_bits) - c_pm and p % 3 == 1
    assert is_prime_exact(p) and is_prime_exact(r_exp)
    r = count_points_j0_exact(p, b)
    assert r == r_exp and r != p
    assert (yP * yP - (xP ** 3 + b)) % p == 0
    assert beta != 1 and (beta * beta + beta + 1) % p == 0
    assert lam != 1 and (lam * lam + lam + 1) % r == 0
    assert ec_mul_j0(lam, (xP, yP), p) == ((beta * xP) % p, yP)

    # 2. Part 1: u = x^3 division polynomials & Eisenstein multiplication polynomials
    part1 = verify_a0_fpoly_and_eisenstein(p, b, r, beta, lam, xP, yP, k_bits)

    # 3. Reduced L_GLV basis (v1, v2) and exact fundamental domain F = {t1*v1 + t2*v2 : t1, t2 in [0, 1)}
    v1, v2 = find_glv_basis(r, lam)
    a1, b1 = v1
    a2, b2_v = v2  # (-b1, a1 - b1)

    # Bounding box of fundamental parallelogram F + shift verification margin
    corners = [(0, 0), v1, v2, (a1 + a2, b1 + b2_v)]
    u_lo = min(c[0] for c in corners) - 2
    u_hi = max(c[0] for c in corners) + 2
    v_lo = min(c[1] for c in corners) - 2
    v_hi = max(c[1] for c in corners) + 2

    # Ensure box also covers 2D QP shift window [-S, S]^2 + v1, v2 and 2D FFT grid
    S_qp = 10
    fft2_M = 32 if k_bits <= 12 else (64 if k_bits <= 14 else 128)
    U_max = max(abs(u_lo), abs(u_hi), abs(a1) + S_qp + 3, abs(a2) + S_qp + 3, fft2_M // 2 + 2)
    V_max = max(abs(v_lo), abs(v_hi), abs(b1) + S_qp + 3, abs(b2_v) + S_qp + 3, fft2_M // 2 + 2)

    rows, H, Vm, W1 = build_2d_net_box(p, b, beta, xP, yP, U_max, V_max)

    def get_psi(u, v):
        return rows[v + Vm][u + H]

    # Precompute all x([n]P) for 1 <= n < r in O(r)
    x_by_n = all_x_coords_j0(p, xP, yP, r)

    # Extract exact fundamental domain F: (u, v) with 0 <= det(u,v; v2) < r and 0 <= det(v1; u,v) < r
    # Since det(v1, v2) = r > 0:
    #   t1 = (u*b2_v - v*a2) / r in [0, 1)  <=>  0 <= u*b2_v - v*a2 < r
    #   t2 = (a1*v - b1*u) / r in [0, 1)    <=>  0 <= a1*v - b1*u < r
    fund_pts = []
    seen_n = bytearray(r)
    for v in range(v_lo, v_hi + 1):
        for u in range(u_lo, u_hi + 1):
            num1 = u * b2_v - v * a2
            num2 = a1 * v - b1 * u
            if 0 <= num1 < r and 0 <= num2 < r:
                n = (u + v * lam) % r
                assert seen_n[n] == 0, "Duplicate scalar in fundamental domain!"
                seen_n[n] = 1
                fund_pts.append((u, v, n))
    assert len(fund_pts) == r, f"Fundamental domain size {len(fund_pts)} != {r}"

    # Verify 100% of fundamental domain: zero-set, x-coordinate formula, and G_6-equivariance!
    # Use Montgomery batch inversion for Psi(u, v) on F \ {(0, 0)} to verify x([u + v*lam]P) in O(r)!
    nz_pts = []
    nz_psi_vals = []
    zeros_in_F = 0
    g6_checked = 0
    for (u, v, n) in fund_pts:
        val = get_psi(u, v)
        if n == 0:
            assert u == 0 and v == 0 and val == 0
            zeros_in_F += 1
        else:
            assert val != 0, f"Unexpected zero at ({u},{v})"
            nz_pts.append((u, v, n, val))
            nz_psi_vals.append(val)
        # Check G_6 equivariance when rotated point lies in computed box
        ru, rv = -v, u - v
        if abs(ru) <= U_max and abs(rv) <= V_max:
            assert get_psi(ru, rv) == (beta * val) % p
            g6_checked += 1

    assert zeros_in_F == 1 and len(nz_pts) == r - 1
    inv_psi = batch_inv(nz_psi_vals, p)
    for idx, (u, v, n, val) in enumerate(nz_pts):
        ip = inv_psi[idx]
        x_net = (xP - get_psi(u + 1, v) * get_psi(u - 1, v) % p * ip % p * ip) % p
        assert x_net == x_by_n[n], f"x-coord mismatch at ({u},{v}) n={n}"

    # Verify 2D quasi-periodicity along BOTH v1 and v2 on [-S_qp, S_qp]^2 (441 points each)
    assert get_psi(a1, b1) == 0 and get_psi(a2, b2_v) == 0
    A1 = (get_psi(2 + a1, b1) * pow((W1[2] * get_psi(1 + a1, b1)) % p, p - 2, p)) % p
    c1 = (get_psi(1 + a1, b1) * pow(A1, p - 2, p)) % p
    B1 = (get_psi(a1, 1 + b1) * pow((c1 * beta) % p, p - 2, p)) % p
    # Check c1^2 == A1^a1 * B1^b1 (Lean theorem qp_const_sq_identity)
    assert (c1 * c1) % p == (pow(A1, a1, p) * pow(B1, b1, p)) % p
    A2 = pow((A1 * B1) % p, p - 2, p)
    B2 = A1
    c2 = c1
    qp_pairs = 0
    for u in range(-S_qp, S_qp + 1):
        pA1 = pow(A1, u, p)
        pA2 = pow(A2, u, p)
        for v in range(-S_qp, S_qp + 1):
            base = get_psi(u, v)
            assert get_psi(u + a1, v + b1) == (c1 * pA1 % p * pow(B1, v, p) % p * base) % p
            assert get_psi(u + a2, v + b2_v) == (c2 * pA2 % p * pow(B2, v, p) % p * base) % p
            qp_pairs += 1

    # 4. Part 3: Quantitative bias, Fourier, collision multiplicity, and pseudo-Mersenne bit-weight tests
    Ltab = legendre_table(p)
    half_r = r / 2.0
    # Arrays over F \ {(0,0)}
    leg_net_01 = [0] * (r - 1)
    t_u_mod2 = [0] * (r - 1)
    t_v_mod2 = [0] * (r - 1)
    t_n_mod2 = [0] * (r - 1)
    t_n_msb = [0] * (r - 1)
    pop_hi = [0] * (r - 1)
    sig_net_by_n = [0.0] * r
    mult = [0] * p
    total_pop = 0

    for idx, (u, v, n, val) in enumerate(nz_pts):
        lv = Ltab[val]
        leg_net_01[idx] = 0 if lv == -1 else 1
        sig_net_by_n[n] = float(lv)
        t_u_mod2[idx] = u & 1
        t_v_mod2[idx] = v & 1
        t_n_mod2[idx] = n & 1
        t_n_msb[idx] = 0 if n < half_r else 1
        pc = val.bit_count()
        total_pop += pc
        pop_hi[idx] = 1 if pc * 2 >= k_bits else 0
        mult[val] += 1

    # Attacker-observable G_6-invariant u_Q = x([n]P)^3 mod p Legendre symbol L_u(n) = (x([n]P)^3 / p)
    # Note: (x^3 / p) = (x / p) since x^2 is a square!
    Lu_01 = [0 if Ltab[x_by_n[n]] == -1 else 1 for n in range(1, r)]
    t_all_mod2 = [n & 1 for n in range(1, r)]
    t_all_mod3 = [n % 3 for n in range(1, r)]
    t_all_msb = [0 if n < half_r else 1 for n in range(1, r)]

    # 2D FFT on centered M x M grid of (Psi(u, v) / p)
    half_M = fft2_M // 2
    grid2d = [
        [float(Ltab[get_psi(u, v)]) for u in range(-half_M, half_M)]
        for v in range(-half_M, half_M)
    ]

    # Value-collision multiplicity of Psi(u, v) mod p across F \ {(0, 0)}
    hist = [0, 0, 0, 0, 0]
    distinct = 0
    max_mult = 0
    coll_pairs = 0
    for v in range(1, p):
        cv = mult[v]
        if cv > max_mult:
            max_mult = cv
        if cv > 0:
            distinct += 1
            coll_pairs += cv * (cv - 1) // 2
        hist[min(cv, 4)] += 1
    lam_p = (r - 1) / (p - 1)
    exp_coll = (r - 1) * (r - 2) / (2.0 * (p - 1))
    probs = [math.exp(-lam_p) * (lam_p ** j) / math.factorial(j) for j in range(4)]
    probs.append(max(1e-12, 1.0 - sum(probs)))
    poisson_chi2 = sum((hist[j] - (p - 1) * probs[j]) ** 2 / ((p - 1) * probs[j]) for j in range(5))
    coll_ind = [1 if mult[val] >= 2 else 0 for (_, _, _, val) in nz_pts]

    return {
        "k": k_bits,
        "c": c_pm,
        "p": p,
        "b": b,
        "r": r,
        "beta": beta,
        "lam": lam,
        "P": [xP, yP],
        "part1_poly": part1,
        "glv_basis": {"v1": list(v1), "v2": list(v2), "norm": r},
        "net_verification": {
            "fund_domain_size": r,
            "x_formula_checks": r - 1,
            "g6_equivariance_checks": g6_checked,
            "zeros_in_fund_domain": zeros_in_F,
            "qp_2d_checks_each_dir": qp_pairs,
            "c1": c1,
            "A1": A1,
            "B1": B1,
            "c1_sq_eq_A1a1_B1b1": True,
        },
        "bias_tests": {
            "L_net_vs_u_mod2": mi_and_chi2(leg_net_01, t_u_mod2, 2, 2),
            "L_net_vs_v_mod2": mi_and_chi2(leg_net_01, t_v_mod2, 2, 2),
            "L_net_vs_n_mod2": mi_and_chi2(leg_net_01, t_n_mod2, 2, 2),
            "L_net_vs_n_msb": mi_and_chi2(leg_net_01, t_n_msb, 2, 2),
            "Lu_xQ3_vs_n_mod2": mi_and_chi2(Lu_01, t_all_mod2, 2, 2),
            "Lu_xQ3_vs_n_mod3": mi_and_chi2(Lu_01, t_all_mod3, 2, 3),
            "Lu_xQ3_vs_n_msb": mi_and_chi2(Lu_01, t_all_msb, 2, 2),
            "fourier_1d_L_net": fourier_1d_radix2_max(sig_net_by_n[1:]),
            "fourier_2d_L_net": fourier_2d_radix2_max(grid2d),
        },
        "value_collisions": {
            "lambda": round(lam_p, 6),
            "distinct_frac": round(distinct / (p - 1), 6),
            "poisson_expected_distinct_frac": round(1.0 - math.exp(-lam_p), 6),
            "max_multiplicity": max_mult,
            "collision_pairs": coll_pairs,
            "expected_collision_pairs": round(exp_coll, 2),
            "collision_ratio": round(coll_pairs / exp_coll, 6),
            "poisson_gof_chi2_df4": round(poisson_chi2, 4),
            "coll_ind_vs_n_mod2": mi_and_chi2(coll_ind, t_n_mod2, 2, 2),
        },
        "pseudo_mersenne_bit_weight": {
            "mean_bit_density": round(total_pop / ((r - 1) * k_bits), 6),
            "pop_hi_vs_n_mod2": mi_and_chi2(pop_hi, t_n_mod2, 2, 2),
            "pop_hi_vs_n_msb": mi_and_chi2(pop_hi, t_n_msb, 2, 2),
        },
    }


def main():
    t0 = time.time()
    results = [analyze_curve(c) for c in CURVES]

    total_x_checks = sum(c["net_verification"]["x_formula_checks"] for c in results)
    total_g6_checks = sum(c["net_verification"]["g6_equivariance_checks"] for c in results)
    total_eis_alphas = sum(c["part1_poly"]["eisenstein_alphas_verified"] for c in results)
    max_mi_Lnet_n_mod2 = max(c["bias_tests"]["L_net_vs_n_mod2"]["mi_bits"] for c in results)
    max_mi_Lu_n_mod2 = max(c["bias_tests"]["Lu_xQ3_vs_n_mod2"]["mi_bits"] for c in results)
    max_mi_Lu_n_msb = max(c["bias_tests"]["Lu_xQ3_vs_n_msb"]["mi_bits"] for c in results)
    max_fft1d_norm = max(c["bias_tests"]["fourier_1d_L_net"]["norm_sqrt_NlogN"] for c in results)
    max_fft2d_norm = max(c["bias_tests"]["fourier_2d_L_net"]["norm_sqrt_NlogN"] for c in results)
    c18 = results[-1]

    lean_path = os.path.join(HERE, "EisensteinNet2DTheory.lean")
    lean_sha256 = None
    if os.path.exists(lean_path):
        with open(lean_path, "rb") as f:
            lean_sha256 = hashlib.sha256(f.read()).hexdigest()

    out = {
        "task": "T-1164",
        "branch": "R16.2",
        "lean_file": "EisensteinNet2DTheory.lean",
        "lean_sha256": lean_sha256,
        "curves_certified": len(results),
        "bits": [c["k"] for c in results],
        "total_x_formula_checks": total_x_checks,
        "total_g6_equivariance_checks": total_g6_checks,
        "total_eisenstein_alphas_verified": total_eis_alphas,
        "all_qp_2d_verified": all(c["net_verification"]["c1_sq_eq_A1a1_B1b1"] for c in results),
        "max_mi_Lnet_n_mod2_bits": round(max_mi_Lnet_n_mod2, 8),
        "max_mi_Lu_n_mod2_bits": round(max_mi_Lu_n_mod2, 8),
        "max_mi_Lu_n_msb_bits": round(max_mi_Lu_n_msb, 8),
        "max_fft1d_norm_sqrt_NlogN": round(max_fft1d_norm, 4),
        "max_fft2d_norm_sqrt_NlogN": round(max_fft2d_norm, 4),
        "c18_collision_ratio": c18["value_collisions"]["collision_ratio"],
        "c18_mean_bit_density": c18["pseudo_mersenne_bit_weight"]["mean_bit_density"],
        "curves": results,
    }

    json_path = os.path.join(HERE, "t1164_results.json")
    if "--write" in sys.argv:
        with open(json_path, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"Wrote {json_path} in {time.time() - t0:.2f}s")
    else:
        if os.path.exists(json_path):
            with open(json_path, "r", encoding="utf-8") as f:
                saved = json.load(f)
            assert saved == out, "Recomputed JSON does NOT match saved t1164_results.json!"
            print(f"Verified verbatim match with saved t1164_results.json in {time.time() - t0:.2f}s!")

    summary_keys = {
        "task": out["task"],
        "curves_certified": out["curves_certified"],
        "bits": out["bits"],
        "total_x_formula_checks": out["total_x_formula_checks"],
        "total_g6_equivariance_checks": out["total_g6_equivariance_checks"],
        "total_eisenstein_alphas_verified": out["total_eisenstein_alphas_verified"],
        "all_qp_2d_verified": out["all_qp_2d_verified"],
        "max_mi_Lnet_n_mod2_bits": out["max_mi_Lnet_n_mod2_bits"],
        "max_mi_Lu_n_mod2_bits": out["max_mi_Lu_n_mod2_bits"],
        "max_mi_Lu_n_msb_bits": out["max_mi_Lu_n_msb_bits"],
        "max_fft1d_norm_sqrt_NlogN": out["max_fft1d_norm_sqrt_NlogN"],
        "max_fft2d_norm_sqrt_NlogN": out["max_fft2d_norm_sqrt_NlogN"],
        "c18_collision_ratio": out["c18_collision_ratio"],
        "c18_mean_bit_density": out["c18_mean_bit_density"],
    }
    print(json.dumps(summary_keys, sort_keys=True))


if __name__ == "__main__":
    main()

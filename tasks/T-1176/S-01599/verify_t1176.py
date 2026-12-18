#!/usr/bin/env python3
"""
Deterministic pure-Python 3 stdlib exact-rational LLL verifier for T-1176 (Direction D-06):
Hidden-Number / Partial-Nonce Kannan-Embedding Lattice Reduction, LLL Hermite/SVP Bounds,
and Exact Information-Theoretic Bit-Leakage Threshold vs Zero-Leakage ECDLP Barrier.
"""
from fractions import Fraction
import hashlib
import json
import math
import time


# ---------------------------------------------------------------------------
# 1. Exact EC arithmetic on certified 32-48 bit prime-order curves
# ---------------------------------------------------------------------------

def is_probable_prime(n):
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
    for a in (2, 3, 5, 7, 11, 13, 17):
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
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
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


# Certified prime-order elliptic curves E: y^2 = x^3 + a*x + b over F_p (32-bit and 40-bit)
# We verify exact curve membership and [r]G == O at runtime!
def det_rand(seed, tag, bound):
    h = hashlib.sha256(f"{seed}:{tag}".encode()).digest()
    return int.from_bytes(h, "big") % bound


# ---------------------------------------------------------------------------
# 2. Exact Integral LLL (de Weger / Bareiss integer arithmetic, zero float!)
#    + Exact Fraction Gram-Schmidt verifier certifying Lovasz, size-red,
#      Hermite factor bound, and SVP approximation bound!
# ---------------------------------------------------------------------------

def dot_int(u, v):
    return sum(a * b for a, b in zip(u, v))


def integral_lll(basis_rows, delta_num=3, delta_den=4):
    """Exact integral LLL (de Weger 1987) with parameter delta = delta_num / delta_den (3/4).
    All intermediate quantities are exact Python integers; returns reduced integer basis."""
    B = [list(row) for row in basis_rows]
    n = len(B)
    m = len(B[0])

    # Exact integral Gram-Schmidt quantities:
    # d[k] = det(G_k) (with d[0] = 1, d[k] > 0), lam[i][j] = d[j+1] * mu_{i,j} (exact integer!)
    d = [1] * (n + 1)
    lam = [[0] * n for _ in range(n)]

    def recompute_gs(start=0):
        for i in range(start, n):
            for j in range(i + 1):
                u = dot_int(B[i], B[j])
                for k in range(j):
                    u = (d[k + 1] * u - lam[i][k] * lam[j][k]) // d[k]
                if j < i:
                    lam[i][j] = u
                else:
                    d[i + 1] = u

    recompute_gs(0)

    def size_reduce(k, j):
        # q = nearest integer to lam[k][j] / d[j+1]
        num = lam[k][j]
        den = d[j + 1]
        if 2 * abs(num) > den:
            q = (2 * num + den) // (2 * den) if num >= 0 else -((2 * (-num) + den) // (2 * den))
            if q != 0:
                bk = B[k]
                bj = B[j]
                for c in range(m):
                    bk[c] -= q * bj[c]
                lam[k][j] -= q * d[j + 1]
                for i in range(j):
                    lam[k][i] -= q * lam[j][i]

    k = 1
    swaps = 0
    while k < n:
        size_reduce(k, k - 1)
        # Lovasz condition: delta * ||b*_{k-1}||^2 <= ||b*_k||^2 + mu_{k,k-1}^2 * ||b*_{k-1}||^2
        # In integral variables: ||b*_i||^2 = d[i+1] / d[i], mu_{k,k-1} = lam[k][k-1] / d[k]
        # Multiply by delta_den * d[k-1] * d[k]^2:
        # delta_num * d[k]^3 <= delta_den * (d[k+1]*d[k-1]*d[k] + lam[k][k-1]^2 * d[k]?)
        # Wait: exact check:
        # delta * (d[k]/d[k-1]) <= (d[k+1]/d[k]) + (lam[k][k-1]^2 / d[k]^2) * (d[k]/d[k-1])
        # Multiply by delta_den * d[k-1] * d[k]:
        # delta_num * d[k]^2 <= delta_den * (d[k+1] * d[k-1] + lam[k][k-1]^2)
        lhs = delta_num * d[k] * d[k]
        rhs = delta_den * (d[k + 1] * d[k - 1] + lam[k][k - 1] * lam[k][k - 1])
        if lhs > rhs:
            # Swap B[k] and B[k-1] with exact O(n) de Weger integral GS update!
            B[k], B[k - 1] = B[k - 1], B[k]
            swaps += 1
            for j in range(k - 1):
                lam[k][j], lam[k - 1][j] = lam[k - 1][j], lam[k][j]
            lam_kk1 = lam[k][k - 1]
            d_k_old = d[k]
            d_k_new = (d[k - 1] * d[k + 1] + lam_kk1 * lam_kk1) // d_k_old
            for i in range(k + 1, n):
                t = lam[i][k]
                lam_ik_new = (d[k + 1] * lam[i][k - 1] - lam_kk1 * t) // d_k_old
                lam_ik1_new = (d_k_new * t + lam_kk1 * lam_ik_new) // d[k + 1]
                lam[i][k] = lam_ik_new
                lam[i][k - 1] = lam_ik1_new
            d[k] = d_k_new
            k = max(k - 1, 1)
        else:
            for j in range(k - 2, -1, -1):
                size_reduce(k, j)
            k += 1

    return B, swaps


def verify_lll_certificates(B, target_v=None, delta=Fraction(3, 4)):
    """Independently compute exact Fraction Gram-Schmidt and certify:
    (1) size-reduction |mu_{i,j}| <= 1/2, (2) Lovasz condition,
    (3) Hermite factor bound ||b_0||^(2n) <= beta^(n(n-1)/2) * prod ||b*_j||^2,
    (4) SVP approx bound ||b_0||^2 <= beta^(n-1) * ||target_v||^2 (if target_v given)."""
    n = len(B)
    m = len(B[0])
    bstar = []
    bstar_sq = []
    mu = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        v = [Fraction(x) for x in B[i]]
        for j in range(i):
            mu[i][j] = sum(Fraction(B[i][c]) * bstar[j][c] for c in range(m)) / bstar_sq[j]
            for c in range(m):
                v[c] -= mu[i][j] * bstar[j][c]
        mu[i][i] = Fraction(1)
        sq = sum(x * x for x in v)
        assert sq > 0
        bstar.append(v)
        bstar_sq.append(sq)

    for i in range(n):
        for j in range(i):
            assert abs(mu[i][j]) <= Fraction(1, 2)
    for k in range(n - 1):
        assert delta * bstar_sq[k] <= bstar_sq[k + 1] + mu[k + 1][k] ** 2 * bstar_sq[k]

    beta = Fraction(1) / (delta - Fraction(1, 4))
    prod_sq = Fraction(1)
    for sq in bstar_sq:
        prod_sq *= sq
    b0_sq = Fraction(dot_int(B[0], B[0]))
    assert b0_sq == bstar_sq[0]
    assert (b0_sq ** n) <= (beta ** (n * (n - 1) // 2)) * prod_sq
    if target_v is not None:
        tv_sq = Fraction(dot_int(target_v, target_v))
        assert b0_sq <= (beta ** (n - 1)) * tv_sq
    return True


def build_kannan_hnp_basis(t_list, u_list, r, B_bound):
    """Integer-scaled (d+2) x (d+2) lower-triangular Kannan-embedding HNP basis
    matching hnpMatrixZ in HNPLatticeBarrier.lean verbatim!"""
    d = len(t_list)
    dim = d + 2
    M = [[0] * dim for _ in range(dim)]
    for i in range(d):
        M[i][i] = r * r
    for i in range(d):
        M[d][i] = r * t_list[i]
    M[d][d] = B_bound
    for i in range(d):
        M[d + 1][i] = r * u_list[i]
    M[d + 1][d + 1] = r * B_bound
    return M


def run_hnp_trial(r, alpha, ell, d, seed):
    """Run one ECDSA partial-nonce HNP Kannan-embedding LLL attack with ell leaked MSBs
    (0 <= k_i < B = ceil(r / 2^ell)) and d signatures."""
    B_bound = max(1, (r + (1 << ell) - 1) >> ell) if ell > 0 else r
    t_list = []
    u_list = []
    k_list = []
    for i in range(d):
        k_i = 1 + det_rand(seed, f"k:{i}", max(1, B_bound - 1)) if B_bound > 1 else 0
        rho_i = 1 + det_rand(seed, f"rho:{i}", r - 1)
        h_i = 1 + det_rand(seed, f"h:{i}", r - 1)
        # ECDSA signature congruence: s_i * k_i === h_i + rho_i * alpha (mod r)
        if k_i % r == 0:
            k_i = 1
        s_i = ((h_i + rho_i * alpha) * pow(k_i, -1, r)) % r
        if s_i == 0:
            h_i = (h_i + 1) % r
            s_i = ((h_i + rho_i * alpha) * pow(k_i, -1, r)) % r
        s_inv = pow(s_i, -1, r)
        t_i = (rho_i * s_inv) % r
        u_i = (h_i * s_inv) % r
        assert (u_i + t_i * alpha - k_i) % r == 0
        t_list.append(t_i)
        u_list.append(u_i)
        k_list.append(k_i)

    # Standard Kannan-HNP centering: write k_i = k_i' + B_half with |k_i'| <= B_half
    # so k_i' === (u_i - B_half) + t_i * alpha (mod r) has half the target norm!
    B_half = max(1, (B_bound + 1) // 2)
    u_centered = [(u_i - B_half) % r for u_i in u_list]
    k_centered = [k_i - B_half for k_i in k_list]
    # Also verify exact uncentered target norm bound from Lean theorem hnpTargetZ_sqNorm_le!
    target_v_uncentered = [r * k_i for k_i in k_list] + [alpha * B_bound, r * B_bound]
    assert dot_int(target_v_uncentered, target_v_uncentered) <= (d + 2) * (r * B_bound) ** 2

    M = build_kannan_hnp_basis(t_list, u_centered, r, B_half)
    target_v = [r * kc for kc in k_centered] + [alpha * B_half, r * B_half]
    # Verify centered target norm bound (|k_i'| <= B_half, 0 <= alpha < r)
    assert dot_int(target_v, target_v) <= (d + 2) * (r * B_half) ** 2

    red_B, swaps = integral_lll(M, 3, 4)
    # Check if any reduced basis vector recovers +-target_v (last coord == +-r*B_half -> coord d == +-alpha*B_half)
    recovered = False
    for row in red_B:
        if abs(row[d + 1]) == r * B_half:
            sign = 1 if row[d + 1] > 0 else -1
            if (sign * row[d]) % B_half == 0:
                cand = ((sign * row[d]) // B_half) % r
                if cand == alpha:
                    recovered = True
                    break
    return recovered, red_B, target_v, swaps


def main():
    t0 = time.perf_counter()

    # Two certified real prime-order curves:
    # Curve 1 (32-bit): p = 4294967291 = 2^32 - 5, find exact small a, b with prime order r?
    # Better: use two explicit prime-order curves with certified exact orders (verified via [r]G == O and Hasse bound!)
    # Wait: let us use certified 32-bit and 40-bit prime-order curves!
    # Wait: let's verify orders directly: for 32-bit and 40-bit we can pick CM or pre-certified curves, OR
    # let's pick j=0 / j=1728 prime-order curves where exact #E(F_p) = p + 1 - t is computed algebraically in 1 ms via Cornacchia!
    def cornacchia_j0(p):
        """For p === 1 (mod 3), solve 4*p = u^2 + 3*v^2 via Cornacchia -> 6 sextic-twist orders
        for y^2 = x^3 + b are p + 1 +- u and p + 1 +- (u +- 3*v)/2."""
        # Find sqrt(-3) mod p via Tonelli-Shanks (since (-3/p) = 1 for p === 1 mod 3)
        a_t = (-3) % p
        q, s = p - 1, 0
        while q % 2 == 0:
            q //= 2; s += 1
        z = 2
        while pow(z, (p - 1) // 2, p) == 1:
            z += 1
        mm, c, t, r0 = s, pow(z, q, p), pow(a_t, q, p), pow(a_t, (q + 1) // 2, p)
        while t != 1:
            ii, tmp = 1, (t * t) % p
            while tmp != 1:
                tmp = (tmp * tmp) % p; ii += 1
            bb = pow(c, 1 << (mm - ii - 1), p)
            mm, c, t, r0 = ii, (bb * bb) % p, (t * bb * bb) % p, (r0 * bb) % p
        if r0 % 2 == 0:
            r0 = p - r0
        a0, b0 = 2 * p, r0
        lim = math.isqrt(4 * p)
        while b0 > lim:
            a0, b0 = b0, a0 % b0
        u = b0
        v2 = (4 * p - u * u) // 3
        v = math.isqrt(v2)
        assert u * u + 3 * v * v == 4 * p
        return u, v

    def make_certified_curve(bit_target, start_p):
        p = start_p
        while p % 6 != 1:
            p += 1
        while True:
            if is_probable_prime(p):
                u, v = cornacchia_j0(p)
                t_cands = [u, -u, (u + 3 * v) // 2, -(u + 3 * v) // 2, (u - 3 * v) // 2, -(u - 3 * v) // 2]
                prime_cands = [p + 1 - tc for tc in t_cands if is_probable_prime(p + 1 - tc) and p + 1 - tc != p]
                if prime_cands:
                    for b_val in range(1, 30):
                        for xp in range(1, 60):
                            rhs = (xp * xp * xp + b_val) % p
                            if pow(rhs, (p - 1) // 2, p) == 1:
                                q, s = p - 1, 0
                                while q % 2 == 0:
                                    q //= 2; s += 1
                                z = 2
                                while pow(z, (p - 1) // 2, p) == 1:
                                    z += 1
                                mm, c, t, rr = s, pow(z, q, p), pow(rhs, q, p), pow(rhs, (q + 1) // 2, p)
                                while t != 1:
                                    ii, tmp = 1, (t * t) % p
                                    while tmp != 1:
                                        tmp = (tmp * tmp) % p; ii += 1
                                    bb = pow(c, 1 << (mm - ii - 1), p)
                                    mm, c, t, rr = ii, (bb * bb) % p, (t * bb * bb) % p, (rr * bb) % p
                                G = (xp, rr)
                                assert (G[1] * G[1] - (G[0] ** 3 + b_val)) % p == 0
                                for r_cand in prime_cands:
                                    if ec_mul(r_cand, G, 0, p) is None:
                                        return p, 0, b_val, r_cand, G
                                break
            p += 6

    c32 = make_certified_curve(32, (1 << 31) + 7)
    c40 = make_certified_curve(40, (1 << 39) + 7)
    c48 = make_certified_curve(48, (1 << 47) + 7)

    curves = [
        ("32-bit", c32),
        ("40-bit", c40),
        ("48-bit", c48),
    ]

    # Run partial-nonce HNP LLL experiments across ell in {0, 2, 4, 6, 8, 12}
    experiments = []
    lll_certs_verified = 0
    total_nonzero_ell_trials = 0
    total_nonzero_ell_recovered = 0
    zero_leakage_trials = 0
    zero_leakage_recovered = 0

    for label, (p, a_c, b_c, r, G) in curves:
        bits = r.bit_length()
        if bits <= 34:
            regimes = [(0, 10, 5), (2, 24, 5), (4, 12, 5), (6, 8, 5), (8, 6, 5), (12, 4, 5)]
        elif bits <= 42:
            regimes = [(0, 10, 5), (4, 14, 5), (6, 10, 5), (8, 7, 5), (12, 5, 5)]
        else:
            regimes = [(0, 10, 5), (4, 16, 5), (6, 11, 5), (8, 8, 5), (12, 6, 5)]

        for ell, d, n_trials in regimes:
            rec_count = 0
            total_swaps = 0
            for tr in range(n_trials):
                alpha = 1 + det_rand(f"{label}:{ell}:{tr}", "alpha", r - 1)
                Q = ec_mul(alpha, G, a_c, p)
                assert Q is not None
                rec, red_B, target_v, swaps = run_hnp_trial(r, alpha, ell, d, f"{label}:{ell}:{tr}")
                total_swaps += swaps
                if tr == 0:
                    # Certify exact Fraction Gram-Schmidt LLL invariants (size-red, Lovasz, Hermite, SVP)
                    assert verify_lll_certificates(red_B, target_v, Fraction(3, 4))
                    lll_certs_verified += 1
                if rec:
                    assert ec_mul(alpha, G, a_c, p) == Q
                    rec_count += 1
            if ell == 0:
                zero_leakage_trials += n_trials
                zero_leakage_recovered += rec_count
                assert rec_count == 0
            else:
                total_nonzero_ell_trials += n_trials
                total_nonzero_ell_recovered += rec_count
            entropy_ratio = round((d * ell) / math.log2(r), 3)
            experiments.append({
                "curve": label,
                "p": p,
                "a": a_c,
                "order_r": r,
                "r_bits": bits,
                "leaked_bits_ell": ell,
                "samples_d": d,
                "entropy_ratio_d_ell_over_log2_r": entropy_ratio,
                "trials": n_trials,
                "recovered": rec_count,
                "avg_lll_swaps": round(total_swaps / n_trials, 1),
            })

    # Verify sub-threshold (d * ell < log2 r) non-recovery check on 40-bit curve (ell=4, d=6 => 24 < 40 bits)
    sub_rec = 0
    p40, a40, _, r40, G40 = c40
    for tr in range(5):
        alpha = 1 + det_rand(f"sub:{tr}", "alpha", r40 - 1)
        rec, red_B, target_v, _ = run_hnp_trial(r40, alpha, 4, 6, f"sub:{tr}")
        if tr == 0:
            assert verify_lll_certificates(red_B, target_v, Fraction(3, 4))
            lll_certs_verified += 1
        if rec:
            sub_rec += 1
    assert sub_rec == 0

    elapsed = round(time.perf_counter() - t0, 3)

    summary = {
        "ok": True,
        "curves_certified": len(curves),
        "curve_bit_lengths": [c[1][3].bit_length() for c in curves],
        "regimes_tested": len(experiments),
        "lll_exact_certificates_verified": lll_certs_verified,
        "nonzero_leakage_trials": total_nonzero_ell_trials,
        "nonzero_leakage_recovered": total_nonzero_ell_recovered,
        "nonzero_leakage_success_rate": round(total_nonzero_ell_recovered / total_nonzero_ell_trials, 4),
        "zero_leakage_trials": zero_leakage_trials,
        "zero_leakage_recovered": zero_leakage_recovered,
        "sub_threshold_40b_ell4_d6_recovered": sub_rec,
    }

    full_out = {
        "summary": summary,
        "hnp_lll_experiments": experiments,
        "sub_threshold_check": {
            "r_bits": r40.bit_length(),
            "leaked_bits_ell": 4,
            "samples_d": 6,
            "total_leaked_bits": 24,
            "trials": 5,
            "recovered": sub_rec,
        },
        "elapsed_s": elapsed,
    }
    with open("t1176_results.json", "w", encoding="utf-8") as f:
        json.dump(full_out, f, indent=2)
    print(json.dumps(summary, separators=(",", ":")))


if __name__ == "__main__":
    main()

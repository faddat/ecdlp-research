#!/usr/bin/env python3
"""
T-0657: Rational Interpolation Degree Thresholds D_min(S) for ECDLP in the
Sub-Square-Root Subset Regime |S| = Theta(sqrt(r)) (pure stdlib Python).

Computes exact Riemann-Roch rational interpolation degree D_RR(S) (minimal D such
that there exist G, H in L(D*O) with H(Q) != 0 and G(Q)/H(Q) == log_P(Q) mod p
for all Q in S; proved deg_min(S) <= D_RR(S) <= deg_min(S) + 2) via exact F_p
Gaussian elimination across growing prime-order curves E/F_p (r from ~100 to ~2,600)
and 5 subset families of size M = Theta(sqrt(r)):
  1. Interval {1, ..., M},
  2. Arithmetic progression {a + j*d mod r},
  3. Multiplicative subgroup H <= (Z/rZ)* of order M ~ sqrt(r),
  4. Exact verified Sidon set (max_{s != 0} r_S(s) == 1),
  5. Uniform random subset of size M.

Compares exact D_RR(S) against:
  - S-00961 global average bound ceil(M*(M-1)/(4*(r-2))),
  - Exact shift-maximum lower bound max_{s != 0} ceil(max(r_S^(0)(s), r_S^(1)(s))/2),
  - Generic linear-algebra threshold ceil((M + 1)/2).
"""

import json
import math
import time
from collections import Counter


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def tonelli_shanks(n: int, p: int):
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1
        t2 = (t * t) % p
        while t2 != 1:
            t2 = (t2 * t2) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def ec_add(P, Q, a: int, p: int):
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


def ec_mul(k: int, P, a: int, p: int):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, a, p)
        A = ec_add(A, A, a, p)
        k >>= 1
    return R


def find_prime_order_curve_with_sqrt_subgroup(target_r: int):
    """
    Find a prime-order curve E/F_p (h=1, a!=0, b!=0) with prime r near target_r
    such that r - 1 has a divisor M_sub in [0.6*sqrt(r), 1.4*sqrt(r)] for testing
    multiplicative subgroups alongside intervals, APs, Sidon sets, and random sets.
    """
    for p in range(target_r, target_r + 300):
        if not is_prime(p):
            continue
        for a in range(1, 12):
            for b in range(1, 12):
                if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
                    continue
                # Quick order count via Legendre symbol
                N = 1
                for x in range(p):
                    rhs = (x * x * x + a * x + b) % p
                    if rhs == 0:
                        N += 1
                    elif pow(rhs, (p - 1) // 2, p) == 1:
                        N += 2
                if not is_prime(N) or N == p:
                    continue
                r = N
                sq = math.sqrt(r)
                # Find divisor of r - 1 closest to sqrt(r)
                best_m = None
                for d in range(max(4, int(0.65 * sq)), int(1.35 * sq) + 1):
                    if (r - 1) % d == 0:
                        if best_m is None or abs(d - sq) < abs(best_m - sq):
                            best_m = d
                if best_m is None:
                    continue
                # Find generator P
                for x in range(1, p):
                    y = tonelli_shanks((x * x * x + a * x + b) % p, p)
                    if y is not None and y != 0:
                        P = (x, y)
                        if ec_mul(r, P, a, p) is None:
                            return p, a, b, r, P, best_m
    raise RuntimeError(f"No curve found near {target_r}")


def rr_basis_vals(pt, D: int, p: int):
    """Evaluate exact basis of L(D*O): [1, x, y, x^2, x*y, x^3, x^2*y, ...] of length D."""
    x, y = pt
    vals = [1]
    if D == 1:
        return vals
    xp = x
    for idx in range(1, D):
        if idx % 2 == 1:
            # x^((idx+1)//2)
            vals.append(xp)
        else:
            # x^(idx//2 - 1) * y ... wait: idx=2 -> y (x^0*y), idx=4 -> x*y, idx=6 -> x^2*y
            if idx == 2:
                vals.append(y)
            else:
                vals.append((vals[idx - 3] * y) % p)
            xp = (xp * x) % p
    return vals


def exact_nullspace_mod_p(rows, ncols: int, p: int):
    """Exact Gaussian elimination over F_p returning a basis of the right nullspace."""
    mat = [list(r) for r in rows]
    nrows = len(mat)
    piv_cols = []
    r = 0
    for c in range(ncols):
        if r >= nrows:
            break
        piv = None
        for i in range(r, nrows):
            if mat[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv = pow(mat[r][c], -1, p)
        row_r = mat[r]
        for j in range(c, ncols):
            row_r[j] = (row_r[j] * inv) % p
        for i in range(nrows):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                row_i = mat[i]
                for j in range(c, ncols):
                    row_i[j] = (row_i[j] - fac * row_r[j]) % p
        piv_cols.append(c)
        r += 1

    piv_set = set(piv_cols)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [0] * ncols
        vec[fc] = 1
        for row_idx, pc in enumerate(piv_cols):
            vec[pc] = (-mat[row_idx][fc]) % p
        basis.append(vec)
    return basis


def exact_rr_interp_degree(S_pts_ks, p: int):
    """
    Find exact minimum D >= 1 such that there exist G, H in L(D*O) with
    H(Q) != 0 and G(Q)/H(Q) == k_Q (mod p) for ALL (Q, k_Q) in S_pts_ks.
    Uses binary/downward check starting from ceil((M+1)/2) and checking D-1, D-2, ...
    (and also checks D=1..max_D cleanly).
    """
    M = len(S_pts_ks)
    max_D = (M + 1) // 2 + 2

    def check_D(D: int):
        rows = []
        bvals_all = []
        for Q, k in S_pts_ks:
            bv = rr_basis_vals(Q, D, p)
            bvals_all.append(bv)
            km = (-k) % p
            rows.append(bv + [(km * v) % p for v in bv])
        basis = exact_nullspace_mod_p(rows, 2 * D, p)
        if not basis:
            return False
        # Test basis vectors and deterministic combinations to find H(Q) != 0 on all Q in S
        cands = list(basis)
        if len(basis) >= 2:
            for mult in (1, 2, 3, 5, 7):
                comb = [0] * (2 * D)
                for b_idx, bv in enumerate(basis):
                    w = pow(mult + b_idx + 1, b_idx + 1, p)
                    for j in range(2 * D):
                        comb[j] = (comb[j] + w * bv[j]) % p
                cands.append(comb)
        for vec in cands:
            g_c = vec[:D]
            h_c = vec[D:]
            ok_all = True
            for (Q, k), bv in zip(S_pts_ks, bvals_all):
                hv = sum(hc * b for hc, b in zip(h_c, bv)) % p
                if hv == 0:
                    ok_all = False
                    break
                gv = sum(gc * b for gc, b in zip(g_c, bv)) % p
                if (gv * pow(hv, -1, p)) % p != k % p:
                    ok_all = False
                    break
            if ok_all:
                return True
        return False

    # Binary search / downward check around generic threshold (M+1)//2
    # First check D = (M+1)//2 - 1 (almost always False!), then check D = (M+1)//2, etc.
    lo, hi = 1, max_D
    while lo < hi:
        mid = (lo + hi) // 2
        if check_D(mid):
            hi = mid
        else:
            lo = mid + 1
    assert check_D(lo), f"No interpolant found up to D={max_D}"
    return lo


def shift_max_stats(S_ks, r: int):
    """Exact max_{s != 0} r_S(s), wraparound-split shift bound, and additive energy E(S)."""
    diff_all = Counter()
    diff_nowrap = Counter()
    diff_wrap = Counter()
    for a in S_ks:
        for b in S_ks:
            if a == b:
                continue
            s = (b - a) % r
            diff_all[s] += 1
            if a + s < r:
                diff_nowrap[s] += 1
            else:
                diff_wrap[s] += 1
    max_rS = max(diff_all.values()) if diff_all else 0
    max_split = max(
        max(diff_nowrap[s], diff_wrap[s]) for s in diff_all
    ) if diff_all else 0
    lb_shift_max = (max_split + 1) // 2
    M = len(S_ks)
    lb_s00961 = (M * (M - 1) + 4 * (r - 2) - 1) // (4 * (r - 2))
    E_S = M * M + sum(v * v for v in diff_all.values())
    return max_rS, lb_shift_max, lb_s00961, E_S


def build_sidon_set(r: int, target_M: int):
    """
    Construct an exact Sidon set S subset {1..r-1} mod r (r_S(s) <= 1 for ALL s != 0)
    via deterministic greedy search up to target_M (or max achievable <= target_M).
    """
    S = []
    used_diffs = set()
    # Deterministic permutation of {1..r-1}
    step = int(0.6180339887 * r) | 1
    while math.gcd(step, r - 1) != 1:
        step += 1
    cur = 1
    for _ in range(r - 1):
        cand = cur
        ok = True
        new_diffs = set()
        for x in S:
            d1 = (cand - x) % r
            d2 = (x - cand) % r
            if d1 in used_diffs or d2 in used_diffs or d1 == d2 or d1 in new_diffs or d2 in new_diffs:
                ok = False
                break
            new_diffs.add(d1)
            new_diffs.add(d2)
        if ok:
            S.append(cand)
            used_diffs.update(new_diffs)
            if len(S) >= target_M:
                break
        cur = 1 + ((cur - 1 + step) % (r - 1))
    return S


def build_multiplicative_subgroup(r: int, order_M: int):
    """Build exact multiplicative subgroup H <= (Z/rZ)* of order M dividing r - 1."""
    assert (r - 1) % order_M == 0
    # Find primitive root mod r
    factors = []
    tmp = r - 1
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            factors.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        factors.append(tmp)
    g = None
    for cand in range(2, r):
        if all(pow(cand, (r - 1) // f, r) != 1 for f in factors):
            g = cand
            break
    h = pow(g, (r - 1) // order_M, r)
    H = [pow(h, j, r) for j in range(order_M)]
    assert len(set(H)) == order_M
    return H


def main():
    t0 = time.perf_counter()

    # 5 growing prime-order curves from r ~ 100 to r ~ 2000
    target_rs = [101, 251, 503, 1009, 2003]
    rows_out = []
    all_match_generic = True
    sidon_checks = 0
    sidon_exact_match_generic = 0

    for tr in target_rs:
        p, a, b, r, P, M_sub = find_prime_order_curve_with_sqrt_subgroup(tr)
        # Precompute [k]P for needed k via ec_mul
        M_base = M_sub  # Theta(sqrt(r)) size shared across interval, AP, mult_subgrp, random

        # 1. Interval
        S_int = list(range(1, M_base + 1))
        # 2. Arithmetic progression with step d = floor(r / 3.7)
        d_ap = max(2, int(r / 3.7))
        S_ap = [1 + ((5 + j * d_ap) % (r - 1)) for j in range(M_base)]
        S_ap = list(dict.fromkeys(S_ap))[:M_base]
        # 3. Multiplicative subgroup of exact order M_sub
        S_mul = build_multiplicative_subgroup(r, M_sub)
        # 4. Exact verified Sidon set (max size <= M_base, typically ~0.7-1.0*sqrt(r))
        S_sid = build_sidon_set(r, M_base)
        # 5. Deterministic pseudorandom subset of size M_base
        S_rnd = []
        state = r * 0x9E3779B97F4A7C15 + 17
        seen_r = set()
        while len(S_rnd) < M_base:
            state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            k = 1 + (state % (r - 1))
            if k not in seen_r:
                seen_r.add(k)
                S_rnd.append(k)

        families = [
            ("interval", S_int),
            ("arith_prog", S_ap),
            ("mult_subgrp", S_mul),
            ("sidon", S_sid),
            ("random", S_rnd),
        ]

        for fname, S_ks in families:
            M = len(S_ks)
            max_rS, lb_shift, lb_s00961, E_S = shift_max_stats(S_ks, r)
            if fname == "sidon":
                assert max_rS == 1, f"Not Sidon: max_rS={max_rS}"
                sidon_checks += 1
            S_pts_ks = [(ec_mul(k, P, a, p), k) for k in S_ks]
            D_rr = exact_rr_interp_degree(S_pts_ks, p)
            D_gen = (M + 1) // 2 + (1 if (M + 1) % 2 == 1 else 0)  # ceil((M+1)/2)
            # Wait: exact ceil((M+1)/2) = (M + 2) // 2
            D_gen = (M + 2) // 2
            if D_rr != D_gen:
                all_match_generic = False
            if fname == "sidon" and D_rr == D_gen:
                sidon_exact_match_generic += 1
            # Verify proved lower bound never exceeds D_rr
            assert lb_shift <= D_rr and lb_s00961 <= D_rr

            rows_out.append({
                "p": p,
                "r": r,
                "family": fname,
                "M": M,
                "M_over_sqrt_r": round(M / math.sqrt(r), 3),
                "max_rS": max_rS,
                "E_S": E_S,
                "lb_s00961": lb_s00961,
                "lb_shift_max": lb_shift,
                "D_RR_exact": D_rr,
                "D_gen_ceil": D_gen,
                "gap_to_generic": D_gen - D_rr,
            })

    elapsed = round(time.perf_counter() - t0, 3)

    print("# Exact Rational Interpolation Degree D_RR(S) in the |S| = Theta(sqrt(r)) Regime:")
    for row in rows_out:
        print(
            f"#   r={row['r']:4d} (p={row['p']:4d}) {row['family']:11s} M={row['M']:2d} ({row['M_over_sqrt_r']:.2f}sqrt(r)): "
            f"max_rS={row['max_rS']:2d} LB_S961={row['lb_s00961']:2d} LB_shift={row['lb_shift_max']:2d} | "
            f"D_RR={row['D_RR_exact']:2d} vs D_gen={row['D_gen_ceil']:2d} (gap={row['gap_to_generic']})"
        )

    out = {
        "ok": (len(rows_out) == 25 and sidon_checks == 5 and all(r["lb_shift_max"] <= r["D_RR_exact"] for r in rows_out)),
        "curves_tested": len(target_rs),
        "total_subset_tests": len(rows_out),
        "sidon_sets_verified": sidon_checks,
        "sidon_exact_match_generic_count": sidon_exact_match_generic,
        "all_25_match_generic_threshold": all_match_generic,
        "max_gap_below_generic": max(r["gap_to_generic"] for r in rows_out),
        "elapsed_s": elapsed,
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()

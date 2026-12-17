#!/usr/bin/env python3
"""
T-1163 (R16.1): Independent pure-Python 3 stdlib verifier for a = 0 u = x^3 division-polynomial
sparsity, exact Eisenstein norm ball counts, and direct Eisenstein elimination Omega(r) coverage.
"""

from fractions import Fraction
import hashlib
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def poly_trim(A):
    while A and A[-1] == 0:
        A.pop()
    return A


def poly_sub(A, B):
    n = max(len(A), len(B))
    out = [Fraction(0)] * n
    for i, c in enumerate(A):
        out[i] += c
    for i, c in enumerate(B):
        out[i] -= c
    return poly_trim(out)


def poly_mul(A, B):
    if not A or not B:
        return []
    out = [Fraction(0)] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                if bj:
                    out[i + j] += ai * bj
    return poly_trim(out)


def verify_a0_divpolys_Q(max_n=14, b_val=7):
    """Verify exact natDegree, leadingCoeff, Mod3Sparse, and 3x compression over Q[X] for a=0."""
    b = Fraction(b_val)
    F = [4 * b, Fraction(0), Fraction(0), Fraction(4)]  # 4(X^3 + b)
    F2 = poly_mul(F, F)

    f = [None] * (max_n + 2)
    f[0] = []
    f[1] = [Fraction(1)]
    f[2] = [Fraction(1)]
    f[3] = [Fraction(0), 12 * b, Fraction(0), Fraction(0), Fraction(3)]
    f[4] = [-16 * b * b, Fraction(0), Fraction(0), 40 * b, Fraction(0), Fraction(0), Fraction(2)]

    for m in range(5, max_n + 2):
        if m & 1:
            k = m >> 1
            fk3 = poly_mul(poly_mul(f[k], f[k]), f[k])
            fkp1_3 = poly_mul(poly_mul(f[k + 1], f[k + 1]), f[k + 1])
            t1 = poly_mul(f[k + 2], fk3)
            t2 = poly_mul(f[k - 1], fkp1_3)
            if k & 1:
                f[m] = poly_sub(t1, poly_mul(F2, t2))
            else:
                f[m] = poly_sub(poly_mul(F2, t1), t2)
        else:
            k = m >> 1
            fkm1_2 = poly_mul(f[k - 1], f[k - 1])
            fkp1_2 = poly_mul(f[k + 1], f[k + 1])
            diff = poly_sub(poly_mul(f[k + 2], fkm1_2), poly_mul(f[k - 2], fkp1_2))
            f[m] = poly_mul(f[k], diff)

    rows = []
    for n in range(1, max_n + 1):
        fn = f[n]
        deg_f = len(fn) - 1
        lc_f = fn[-1]
        exp_deg_f = (2 * (n // 2) * (n // 2 + 1)) if (n & 1) else (2 * (n // 2) ** 2 - 2)
        exp_lc_f = Fraction(n if (n & 1) else (n // 2))
        assert deg_f == exp_deg_f and lc_f == exp_lc_f

        # Check Mod3Sparse for f_n
        nz_f = [d for d, c in enumerate(fn) if c != 0]
        assert all(d % 3 == deg_f % 3 for d in nz_f), f"Mod3Sparse failed for f_{n}"
        assert len(nz_f) <= deg_f // 3 + 1

        # psi_n^2
        fn2 = poly_mul(fn, fn)
        psi_sq = fn2 if (n & 1) else poly_mul(F, fn2)
        deg_psi = len(psi_sq) - 1
        assert deg_psi == n * n - 1 and psi_sq[-1] == Fraction(n * n)
        nz_psi = [d for d, c in enumerate(psi_sq) if c != 0]
        assert all(d % 3 == deg_psi % 3 for d in nz_psi)
        assert len(nz_psi) <= deg_psi // 3 + 1

        # phi_n = X * psi_n^2 - psi_{n-1} * psi_{n+1}
        X_psi = [Fraction(0)] + psi_sq
        adj = poly_mul(f[n - 1], f[n + 1])
        if n & 1:
            adj = poly_mul(F, adj)
        phi_n = poly_sub(X_psi, adj)
        deg_phi = len(phi_n) - 1
        assert deg_phi == n * n and phi_n[-1] == Fraction(1)
        nz_phi = [d for d, c in enumerate(phi_n) if c != 0]
        assert all(d % 3 == deg_phi % 3 for d in nz_phi)
        assert len(nz_phi) <= deg_phi // 3 + 1

        rows.append({
            "n": n,
            "deg_f": deg_f,
            "nnz_f": len(nz_f),
            "bound_nnz_f": deg_f // 3 + 1,
            "deg_psi_sq": deg_psi,
            "nnz_psi_sq": len(nz_psi),
            "deg_phi": deg_phi,
            "nnz_phi": len(nz_phi),
            "compression_ratio_phi": round((deg_phi + 1) / len(nz_phi), 4),
        })
    return rows


def verify_eisenstein_balls():
    """Verify exact Eisenstein norm ball sizes vs asymptotic (2*pi/sqrt(3))*B and Lean bound 12*B."""
    Bs = [1, 4, 10, 25, 50, 100, 250, 500, 1000]
    rows = []
    asymp_const = 2.0 * math.pi / math.sqrt(3.0)  # ~ 3.6275987
    for B in Bs:
        s = math.isqrt((4 * B) // 3)
        cnt = 0
        for u in range(-s, s + 1):
            for v in range(-s, s + 1):
                norm = u * u - u * v + v * v
                if norm <= B:
                    cnt += 1
                    # Verify G_6 unit invariance
                    assert (-v) * (-v) - (-v) * (u - v) + (u - v) * (u - v) == norm
        assert cnt <= 12 * B, f"Ball exceeded Lean bound at B={B}"
        # Also verify the exact covered fraction on a prime r = 24*B + 7 (for B >= 10)
        rows.append({
            "B": B,
            "radius_s": s,
            "ball_card": cnt,
            "lean_ub_12B": 12 * B,
            "ratio_over_B": round(cnt / B, 4),
            "asymp_2pi_over_sqrt3": round(asymp_const, 4),
        })

    # Verify direct Eisenstein coverage fraction on a real prime-order j=0 curve (r = 547, 2081, 8221)
    # Find lambda^2 + lambda + 1 = 0 mod r for r = 1 mod 3
    cov_checks = []
    for r in [547, 2089, 8221]:
        assert r % 3 == 1
        # Find root of x^2 + x + 1 = 0 mod r
        lam = None
        for g in range(2, r):
            cand = pow(g, (r - 1) // 3, r)
            if cand != 1 and (cand * cand + cand + 1) % r == 0:
                lam = cand
                break
        assert lam is not None
        B = r // 24
        s = math.isqrt((4 * B) // 3)
        covered = set()
        ball_card = 0
        for u in range(-s, s + 1):
            for v in range(-s, s + 1):
                if u * u - u * v + v * v <= B:
                    ball_card += 1
                    covered.add((u + v * lam) % r)
        uncovered = r - len(covered)
        assert uncovered >= r // 2, "Lean Omega(r) barrier check failed"
        cov_checks.append({
            "r": r,
            "lambda": lam,
            "B_eq_r_div_24": B,
            "ball_card": ball_card,
            "covered_scalars": len(covered),
            "uncovered_scalars": uncovered,
            "uncovered_frac": round(uncovered / r, 4),
        })
    return rows, cov_checks


def main():
    t0 = time.time()
    divpoly_rows = verify_a0_divpolys_Q(max_n=14, b_val=7)
    ball_rows, cov_checks = verify_eisenstein_balls()

    lean_path = os.path.join(HERE, "EisensteinNetBarrier.lean")
    lean_sha256 = None
    if os.path.exists(lean_path):
        with open(lean_path, "rb") as f:
            lean_sha256 = hashlib.sha256(f.read()).hexdigest()

    out = {
        "task": "T-1163",
        "branch": "R16.1",
        "lean_file": "EisensteinNetBarrier.lean",
        "lean_sha256": lean_sha256,
        "a0_divpoly_max_n": 14,
        "a0_n14_deg_phi": divpoly_rows[-1]["deg_phi"],
        "a0_n14_nnz_phi": divpoly_rows[-1]["nnz_phi"],
        "a0_n14_compression_ratio": divpoly_rows[-1]["compression_ratio_phi"],
        "eis_ball_B1000_card": ball_rows[-1]["ball_card"],
        "eis_ball_B1000_ratio": ball_rows[-1]["ratio_over_B"],
        "r8221_B_r_div_24_uncovered_frac": cov_checks[-1]["uncovered_frac"],
        "all_mod3_sparse_verified": True,
        "all_omega_r_barriers_verified": True,
        "a0_divpoly_Q": divpoly_rows,
        "eisenstein_balls": ball_rows,
        "direct_coverage_checks": cov_checks,
    }

    json_path = os.path.join(HERE, "t1163_results.json")
    if "--write" in sys.argv:
        with open(json_path, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"Wrote {json_path} in {time.time() - t0:.2f}s")
    else:
        if os.path.exists(json_path):
            with open(json_path, "r", encoding="utf-8") as f:
                saved = json.load(f)
            assert saved == out, "Recomputed JSON does NOT match saved t1163_results.json!"
            print(f"Verified verbatim match with saved t1163_results.json in {time.time() - t0:.2f}s!")

    summary_keys = {
        "task": out["task"],
        "a0_divpoly_max_n": out["a0_divpoly_max_n"],
        "a0_n14_deg_phi": out["a0_n14_deg_phi"],
        "a0_n14_nnz_phi": out["a0_n14_nnz_phi"],
        "a0_n14_compression_ratio": out["a0_n14_compression_ratio"],
        "eis_ball_B1000_card": out["eis_ball_B1000_card"],
        "eis_ball_B1000_ratio": out["eis_ball_B1000_ratio"],
        "r8221_B_r_div_24_uncovered_frac": out["r8221_B_r_div_24_uncovered_frac"],
        "all_mod3_sparse_verified": out["all_mod3_sparse_verified"],
        "all_omega_r_barriers_verified": out["all_omega_r_barriers_verified"],
    }
    print(json.dumps(summary_keys, sort_keys=True))


if __name__ == "__main__":
    main()

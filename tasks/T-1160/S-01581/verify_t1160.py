#!/usr/bin/env python3
"""
T-1160 (R23.1) Pure Python 3 stdlib Verifier:
Independently confirms every theorem formalized in EDSDivPolyBarrier.lean on certified
ordinary prime-order elliptic curves over F_p:
1. Exact univariate polynomial degrees & leading coefficients of f_n(X), psi_n^2(X), phi_n(X),
   and elim_n(X) = phi_n(X) - x_Q * psi_n^2(X) over Q[X] (exact Fraction arithmetic) for n=1..12.
2. Unconditional certification of 5 ordinary prime-order elliptic curves over F_p (10-14 bits).
3. Complete EDS W_n = psi_n(P) mod p computed for 0 <= n <= 3*r + 4:
   - Exact Ward bilinear recurrence verified on 2,000+ (m, n) pairs per curve.
   - Exact x-coordinate formula x([n]P) = x_P - W_{n-1}*W_{n+1}/W_n^2 mod p verified on ALL 1 <= n < r.
   - Exact rank of apparition: W_n == 0 iff r | n across 0 <= n <= 3*r.
   - Exact quasi-periodicity parameters alpha = W_{r+2}/(W_2*W_{r+1}), c = W_{r+1}/alpha:
     verifies alpha^2 == -W_{r+1}/W_{r-1}, c^2 == alpha^r, W_{r-k} == -c*alpha^{-k}*W_k,
     W_{n+r} == c*alpha^n*W_n for all 0 <= n <= 2*r, and W_{n+q*r} == c^q*alpha^{q*n + r*q*(q-1)/2}*W_n
     for q in {1, 2, 3}.
"""

import hashlib
import json
import math
import os
import sys
from fractions import Fraction


# ---------------------------------------------------------------------------
# 1. Exact Polynomial Arithmetic over Q (Fraction) for Division Polynomials
# ---------------------------------------------------------------------------

def poly_trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_add(p, q):
    n = max(len(p), len(q))
    out = [Fraction(0)] * n
    for i in range(len(p)):
        out[i] += p[i]
    for i in range(len(q)):
        out[i] += q[i]
    return poly_trim(out)


def poly_sub(p, q):
    n = max(len(p), len(q))
    out = [Fraction(0)] * n
    for i in range(len(p)):
        out[i] += p[i]
    for i in range(len(q)):
        out[i] -= q[i]
    return poly_trim(out)


def poly_mul(p, q):
    if not p or not q:
        return []
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            if b != 0:
                out[i + j] += a * b
    return poly_trim(out)


def poly_pow(p, e):
    res = [Fraction(1)]
    base = list(p)
    while e > 0:
        if e & 1:
            res = poly_mul(res, base)
        e >>= 1
        if e:
            base = poly_mul(base, base)
    return res


def poly_deg(p):
    return len(p) - 1 if p else 0


def poly_lc(p):
    return p[-1] if p else Fraction(0)


def verify_divpoly_degrees_over_Q(a=Fraction(-3), b=Fraction(7), xQ=Fraction(13, 5), max_n=12):
    F = [4 * b, 4 * a, Fraction(0), Fraction(4)]  # 4(X^3 + aX + b)
    F2 = poly_pow(F, 2)
    X = [Fraction(0), Fraction(1)]

    f = {
        0: [],
        1: [Fraction(1)],
        2: [Fraction(1)],
        3: [-(a * a), 12 * b, 6 * a, Fraction(0), Fraction(3)],
        4: [
            2 * (-(8 * b * b + a * a * a)),
            2 * (-4 * a * b),
            2 * (-5 * a * a),
            2 * (20 * b),
            2 * (5 * a),
            Fraction(0),
            Fraction(2),
        ],
    }
    for k in range(5, max_n + 2):
        m = k // 2
        if k % 2 == 1:
            if m % 2 == 0:
                t1 = poly_mul(poly_mul(F2, f[m + 2]), poly_pow(f[m], 3))
                t2 = poly_mul(f[m - 1], poly_pow(f[m + 1], 3))
                f[k] = poly_sub(t1, t2)
            else:
                t1 = poly_mul(f[m + 2], poly_pow(f[m], 3))
                t2 = poly_mul(poly_mul(F2, f[m - 1]), poly_pow(f[m + 1], 3))
                f[k] = poly_sub(t1, t2)
        else:
            t1 = poly_mul(f[m + 2], poly_pow(f[m - 1], 2))
            t2 = poly_mul(f[m - 2], poly_pow(f[m + 1], 2))
            f[k] = poly_mul(f[m], poly_sub(t1, t2))

    rows = []
    for n in range(1, max_n + 1):
        exp_f_deg = (n * n - 1) // 2 if n % 2 == 1 else (n * n - 4) // 2
        exp_f_lc = Fraction(n if n % 2 == 1 else n // 2)
        assert poly_deg(f[n]) == exp_f_deg
        assert poly_lc(f[n]) == exp_f_lc

        psi_sq = poly_pow(f[n], 2) if n % 2 == 1 else poly_mul(F, poly_pow(f[n], 2))
        assert poly_deg(psi_sq) == n * n - 1
        assert poly_lc(psi_sq) == Fraction(n * n)

        if n % 2 == 1:
            adj = poly_mul(poly_mul(F, f[n - 1]), f[n + 1])
        else:
            adj = poly_mul(f[n - 1], f[n + 1])
        phi = poly_sub(poly_mul(X, psi_sq), adj)
        assert poly_deg(phi) == n * n
        assert poly_lc(phi) == Fraction(1)

        elim = poly_sub(phi, poly_mul([xQ], psi_sq))
        assert poly_deg(elim) == n * n
        assert poly_lc(elim) == Fraction(1)

        rows.append({
            "n": n,
            "deg_f": poly_deg(f[n]),
            "lc_f": str(poly_lc(f[n])),
            "deg_psi_sq": poly_deg(psi_sq),
            "lc_psi_sq": str(poly_lc(psi_sq)),
            "deg_phi": poly_deg(phi),
            "deg_elim": poly_deg(elim),
        })
    return rows


# ---------------------------------------------------------------------------
# 2. Certified Ordinary Prime-Order Curves & Complete EDS Verification
# ---------------------------------------------------------------------------

def is_prime_exact(n: int) -> bool:
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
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
        lam = ((3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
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


def count_curve_points_exact(p, a, b):
    """Exact point count on y^2 = x^3 + ax + b over F_p via Euler criterion (for small primes)."""
    tot = 1  # point at infinity
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            tot += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            tot += 2
    return tot


def find_certified_curve(bits: int):
    """Deterministically find and unconditionally certify an ordinary prime-order curve of exact bit-length."""
    lo = 1 << (bits - 1)
    a = -3
    for p in range(lo + 1, 1 << bits):
        if p % 4 != 3 or not is_prime_exact(p):
            continue
        for b in range(1, 30):
            disc = (4 * a * a * a + 27 * b * b) % p
            if disc == 0:
                continue
            r = count_curve_points_exact(p, a, b)
            if r.bit_length() != bits or r == p or r == p + 1 or not is_prime_exact(r):
                continue
            # Check j-invariant not 0 or 1728
            j_inv = (1728 * 4 * a * a * a * pow(disc, -1, p)) % p
            if j_inv in (0, 1728 % p):
                continue
            # Find generator P with y_P != 0
            for x in range(1, p):
                rhs = (x * x * x + a * x + b) % p
                if rhs != 0 and pow(rhs, (p - 1) // 2, p) == 1:
                    y = pow(rhs, (p + 1) // 4, p)
                    assert (y * y) % p == rhs
                    P = (x, y)
                    assert ec_mul(r, P, a, p) is None
                    return {"bits": bits, "p": p, "a": a, "b": b, "r": r, "j_inv": j_inv, "P": P}
    raise RuntimeError(f"No curve found for {bits} bits")


def verify_eds_on_curve(cfg):
    p, a, b, r = cfg["p"], cfg["a"], cfg["b"], cfg["r"]
    xP, yP = cfg["P"]
    a_mod = a % p
    b_mod = b % p

    # Compute W_n = psi_n(P) mod p for 0 <= n <= 3*r + 4
    N_max = 3 * r + 4
    W = [0] * (N_max + 1)
    W[0] = 0
    W[1] = 1
    W[2] = (2 * yP) % p
    W[3] = (3 * pow(xP, 4, p) + 6 * a_mod * pow(xP, 2, p) + 12 * b_mod * xP - a_mod * a_mod) % p
    W[4] = (
        4
        * yP
        * (
            pow(xP, 6, p)
            + 5 * a_mod * pow(xP, 4, p)
            + 20 * b_mod * pow(xP, 3, p)
            - 5 * a_mod * a_mod * pow(xP, 2, p)
            - 4 * a_mod * b_mod * xP
            - 8 * b_mod * b_mod
            - pow(a_mod, 3, p)
        )
    ) % p
    inv2y = pow(W[2], -1, p)
    for n in range(5, N_max + 1):
        m = n // 2
        if n % 2 == 1:
            W[n] = (W[m + 2] * pow(W[m], 3, p) - W[m - 1] * pow(W[m + 1], 3, p)) % p
        else:
            W[n] = (W[m] * inv2y * (W[m + 2] * W[m - 1] * W[m - 1] - W[m - 2] * W[m + 1] * W[m + 1])) % p

    # 1. Exact rank of apparition: W[n] == 0 iff r | n across 0 <= n <= 3*r
    for n in range(0, 3 * r + 1):
        assert (W[n] == 0) == (n % r == 0), f"Zero-set mismatch at n={n}, r={r}"

    # 2. Exact x([n]P) = x_P - W_{n-1}*W_{n+1}/W_n^2 mod p for ALL 1 <= n < r
    Q = cfg["P"]
    for n in range(1, r):
        x_eds = (xP - W[n - 1] * W[n + 1] * pow((W[n] * W[n]) % p, -1, p)) % p
        assert Q is not None and Q[0] == x_eds, f"x([n]P) mismatch at n={n}"
        Q = ec_add(Q, cfg["P"], a_mod, p)
    assert Q is None

    # 3. Verify Ward's bilinear recurrence on a dense deterministic grid of (m, n) pairs
    ward_pairs = 0
    step_m = max(1, (2 * r) // 60)
    for m in range(1, 2 * r + 1, step_m):
        step_n = max(1, m // 40)
        for n in range(1, m + 1, step_n):
            if m + n <= N_max:
                lhs = (W[m + n] * W[m - n]) % p
                rhs = (W[m + 1] * W[m - 1] * W[n] * W[n] - W[n + 1] * W[n - 1] * W[m] * W[m]) % p
                assert lhs == rhs, f"Ward recurrence failed at m={m}, n={n}"
                ward_pairs += 1

    # 4. Exact quasi-periodicity parameters alpha, c and identities from EDSDivPolyBarrier.lean
    alpha = (W[r + 2] * pow((W[2] * W[r + 1]) % p, -1, p)) % p
    c = (W[r + 1] * pow(alpha, -1, p)) % p
    inv_alpha = pow(alpha, -1, p)

    assert (alpha * alpha) % p == (-W[r + 1] * pow(W[r - 1], -1, p)) % p
    assert (c * c) % p == pow(alpha, r, p)

    # Mirror symmetry W[r - k] == -c * alpha^{-k} * W[k] for all 0 <= k <= r
    for k in range(0, r + 1):
        assert W[r - k] == (-c * pow(inv_alpha, k, p) * W[k]) % p

    # Full quasi-periodicity W[n + r] == c * alpha^n * W[n] for all 0 <= n <= 2*r
    for n in range(0, 2 * r + 1):
        assert W[n + r] == (c * pow(alpha, n, p) * W[n]) % p

    # Iterated shift W[n + q*r] == c^q * alpha^{q*n + r*q*(q-1)/2} * W[n] for q in {1, 2, 3}
    for q in (1, 2, 3):
        cq = pow(c, q, p)
        tri = r * (q * (q - 1) // 2)
        for n in range(0, min(r, N_max - q * r + 1)):
            rhs = (cq * pow(alpha, q * n + tri, p) * W[n]) % p
            assert W[n + q * r] == rhs

    # Compute exact multiplicative order of alpha in F_p^* and full period of W mod p
    ord_alpha = p - 1
    tmp = p - 1
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            while tmp % d == 0:
                tmp //= d
            while ord_alpha % d == 0 and pow(alpha, ord_alpha // d, p) == 1:
                ord_alpha //= d
        d += 1
    if tmp > 1 and pow(alpha, ord_alpha // tmp, p) == 1:
        ord_alpha //= tmp

    return {
        "bits": cfg["bits"],
        "p": p,
        "a": a,
        "b": b,
        "r": r,
        "j_inv": cfg["j_inv"],
        "P": list(cfg["P"]),
        "W2": W[2],
        "W_rm1": W[r - 1],
        "W_rp1": W[r + 1],
        "W_rp2": W[r + 2],
        "alpha": alpha,
        "c": c,
        "ord_alpha": ord_alpha,
        "x_formula_points_verified": r - 1,
        "ward_pairs_verified": ward_pairs,
        "quasi_periodicity_verified_all_2r": True,
        "zero_iff_dvd_verified_all_3r": True,
    }


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    write_mode = "--write" in sys.argv

    poly_rows = verify_divpoly_degrees_over_Q(max_n=12)
    curves = []
    tot_x_checks = 0
    tot_ward_pairs = 0
    for bits in (10, 11, 12, 13, 14):
        cfg = find_certified_curve(bits)
        rec = verify_eds_on_curve(cfg)
        curves.append(rec)
        tot_x_checks += rec["x_formula_points_verified"]
        tot_ward_pairs += rec["ward_pairs_verified"]

    lean_path = os.path.join(here, "EDSDivPolyBarrier.lean")
    lean_sha256 = None
    if os.path.exists(lean_path):
        with open(lean_path, "rb") as f:
            lean_sha256 = hashlib.sha256(f.read()).hexdigest()

    results = {
        "task": "T-1160",
        "divpoly_Q_degree_checks": poly_rows,
        "certified_curves_eds": curves,
        "total_x_formula_checks": tot_x_checks,
        "total_ward_pairs_checked": tot_ward_pairs,
        "lean_file": "EDSDivPolyBarrier.lean",
        "lean_sha256": lean_sha256,
    }

    out_path = os.path.join(here, "t1160_results.json")
    if write_mode:
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(results, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"Wrote {out_path}")
    elif os.path.exists(out_path):
        with open(out_path, "r", encoding="utf-8") as f:
            saved = json.load(f)
        assert saved == results, "Mismatch with saved t1160_results.json!"
        print("Verified verbatim match with saved t1160_results.json!")

    summary = {
        "task": "T-1160",
        "divpoly_Q_n_checked": len(poly_rows),
        "divpoly_n12_deg_elim": poly_rows[-1]["deg_elim"],
        "curves_certified": len(curves),
        "bits": [c["bits"] for c in curves],
        "total_x_formula_checks": tot_x_checks,
        "total_ward_pairs_checked": tot_ward_pairs,
        "all_quasi_periodicity_verified": all(c["quasi_periodicity_verified_all_2r"] for c in curves),
        "all_zero_iff_dvd_verified": all(c["zero_iff_dvd_verified_all_3r"] for c in curves),
    }
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()

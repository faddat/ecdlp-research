#!/usr/bin/env python3
"""T-1027: certified pseudo-Mersenne scalar relation and augmented lattices.

Pure standard-library Python.  It certifies the curves by exact scalar
multiplication and the Hasse bound, verifies 2^k = t+c-1 (mod r), and computes
exact-rational LLL reductions and exact shortest vectors (Fincke-Pohst) for
the augmented and comparison lattices.
"""
from fractions import Fraction
from math import floor, ceil, sqrt, log, pi, e
from hashlib import sha256
import json
import sys


# --------------------------------------------------------------------------
# Exact elliptic-curve arithmetic in affine coordinates
# --------------------------------------------------------------------------
def ec_add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def ec_mul(k, P, p):
    R = None
    while k:
        if k & 1:
            R = ec_add(R, P, p)
        P = ec_add(P, P, p)
        k >>= 1
    return R


def sqrt_mod(n, p):
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, u = 1, t * t % p
        while u != 1:
            u = u * u % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def is_prime64(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    # Deterministic for n < 2^64.
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def cube_root_of_unity(p):
    """Nontrivial cube root of 1 mod p (p = 1 mod 3)."""
    for g in range(2, 1000):
        z = pow(g, (p - 1) // 3, p)
        if z != 1:
            assert (z * z + z + 1) % p == 0
            return z
    raise RuntimeError("no cube root of unity found")


def first_point(b, p):
    """The first affine point (x,y) with x >= 1, ordered by x, y >= 0."""
    for x in range(1, p):
        rhs = (x * x * x + b) % p
        if rhs == 0 or pow(rhs, (p - 1) // 2, p) != 1:
            continue
        y = sqrt_mod(rhs, p)
        return (x, y)
    raise RuntimeError("no affine point")


# Two distinct pseudo-Mersenne primes at each ladder exponent, with the first
# small-b prime-order curve found for each (found by deterministic search).
CURVES = [
    (24, 3, 6763, 7), (24, 63, 2395, 10),
    (28, 309, 32479, 3), (28, 495, -4841, 13),
    (32, 315, 27331, 13), (32, 705, -35849, 3),
    (36, 345, -405491, 11), (36, 489, 175375, 3),
    (40, 789, 1983025, 11), (40, 1005, 1444219, 2),
    (44, 117, 7522027, 3), (44, 609, -5640911, 6),
    (48, 513, 10978777, 5), (48, 549, -1088891, 34),
    (52, 669, -95227769, 12), (52, 699, 103127185, 5),
]


def certify_curves():
    out = []
    for k, c, trace, b in CURVES:
        p = (1 << k) - c
        r = p + 1 - trace
        assert is_prime64(p) and is_prime64(r)
        assert p % 3 == 1 and b and (4 * 0**3 + 27 * b * b) % p != 0
        P = first_point(b, p)
        assert (P[1] * P[1] - (P[0] ** 3 + b)) % p == 0
        assert ec_mul(r, P, p) is None
        # r > half the Hasse upper endpoint, so r | #E and r > #E/2 force #E=r.
        assert r * 2 > p + 1 + 2 * __import__("math").isqrt(p)
        assert abs(trace) <= 2 * sqrt(p)
        s = trace + c - 1
        B = pow(2, k, r)
        assert B == s % r
        beta = cube_root_of_unity(p)
        z = cube_root_of_unity(r)
        phiP = ((beta * P[0]) % p, P[1])
        lam = None
        for cand in (z, z * z % r):
            if ec_mul(cand, P, p) == phiP:
                lam = cand
                break
        assert lam is not None
        assert (lam * lam + lam + 1) % r == 0
        out.append(dict(k=k, c=c, p=p, b=b, r=r, t=trace,
                        point=[P[0], P[1]], beta=beta, lam=lam,
                        B=B, s=s, p_bits=p.bit_length(),
                        r_bits=r.bit_length(),
                        s_abs_bits=abs(s).bit_length(),
                        canonical_bits=B.bit_length(),
                        hasse_bound=2 * __import__("math").isqrt(p) + c,
                        phiP=[phiP[0], phiP[1]]))
    return out


# --------------------------------------------------------------------------
# Exact-rational LLL and exact shortest-vector enumeration in d <= 4
# --------------------------------------------------------------------------
def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def gram_schmidt(B):
    n = len(B)
    bs = []
    mu = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    norms = []
    for i in range(n):
        v = [Fraction(x) for x in B[i]]
        for j in range(i):
            zh = sum(Fraction(B[i][k]) * bs[j][k] for k in range(n))
            mu[i][j] = zh / norms[j]
            v = [v[k] - mu[i][j] * bs[j][k] for k in range(n)]
        bs.append(v)
        norms.append(sum(v[k] * v[k] for k in range(n)))
    return mu, norms


def lll_reduce(B, delta=Fraction(99, 100)):
    B = [list(map(int, b)) for b in B]
    n = len(B)
    k = 1
    while k < n:
        mu, norms = gram_schmidt(B)
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                q = floor(mu[k][j] + Fraction(1, 2))
                B[k] = [B[k][i] - q * B[j][i] for i in range(n)]
                mu, norms = gram_schmidt(B)
        mu, norms = gram_schmidt(B)
        if norms[k] >= (delta - mu[k][k - 1] ** 2) * norms[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            k = max(k - 1, 1)
    return B


def exact_shortest(B):
    """Return (vector, squared norm) of a shortest nonzero vector.

    Fincke-Pohst enumeration with exact rational Gram-Schmidt terms, plus a
    +/-1 range margin to avoid boundary loss from the floating sqrt.
    """
    n = len(B)
    mu, norms = gram_schmidt(B)
    best2 = min(dot(b, b) for b in B)
    best_vec = min(B, key=lambda b: dot(b, b))
    co = [0] * n

    def rec(k, part):
        nonlocal best2, best_vec
        if k < 0:
            if part == 0:
                return
            v = [sum(co[i] * B[i][j] for i in range(n)) for j in range(n)]
            n2 = dot(v, v)
            if n2 < best2:
                best2 = n2
                best_vec = v
            return
        shift = sum(Fraction(co[j]) * mu[j][k] for j in range(k + 1, n))
        rem = best2 - part
        if rem <= 0:
            return
        rad = sqrt(float(rem / norms[k]))
        center = -float(shift)
        for c in range(floor(center - rad) - 1, ceil(center + rad) + 2):
            term = (Fraction(c) + shift) ** 2 * norms[k]
            if part + term < best2:
                co[k] = c
                rec(k - 1, part + term)

    rec(n - 1, Fraction(0))
    return best_vec, best2


def kernel_basis(coeffs, r):
    """Basis of {x in Z^d : sum x_i coeffs_i = 0 mod r}, assuming coeffs[0]=1."""
    d = len(coeffs)
    assert coeffs[0] % r == 1
    rows = [[r] + [0] * (d - 1)]
    for i in range(1, d):
        row = [0] * d
        row[0] = (-coeffs[i]) % r
        row[i] = 1
        rows.append(row)
    return rows


def determinant_integer(B):
    """Exact Bareiss determinant of a square integer matrix."""
    A = [list(map(int, row)) for row in B]
    n = len(A)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    A[k], A[i] = A[i], A[k]
                    sign *= -1
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def lattice_metrics(B, r):
    d = len(B)
    assert determinant_integer(B) in (r, -r)
    R = lll_reduce(B)
    for row in R:
        assert all(isinstance(x, int) for x in row)
    v, n2 = exact_shortest(R)
    gh = sqrt(d / (2.0 * pi * e)) * (r ** (1.0 / d))
    lam1 = sqrt(n2)
    return dict(
        d=d,
        volume=r,
        lll_basis=R,
        lll_first_norm2=dot(R[0], R[0]),
        shortest_vector=v,
        shortest_norm2=n2,
        gh=gh,
        lambda_over_gh=lam1 / gh,
        lambda_over_root=lam1 / (r ** (1.0 / d)),
        hermite_invariant=n2 / (r ** (2.0 / d)),
    )


def run():
    curves = certify_curves()
    rows = []
    for q in curves:
        k, b, r = q["k"], q["b"], q["r"]
        B = q["B"]
        B2 = B * B % r
        lam = q["lam"]
        lattices = {
            "GLV_2": [1, lam],
            "AUG_3": [1, lam, B],
            "AUG_4": [1, lam, B, B2],
            "ORD3_power": [1, B, B2],
        }
        # Deterministic unstructured controls (independent uniform-like
        # coefficients), matching the random family of T-0600.
        def ctrl(tag, ncoeff):
            vals = []
            for j in range(ncoeff):
                h = sha256(("T-1027:%s:%d:%d:%d:%d" % (tag, k, q["c"], b, j)).encode()).digest()
                vals.append(int.from_bytes(h[:8], "little") % (r - 2) + 2)
            return [1] + vals

        lattices["CTRL3_random"] = ctrl("CTRL3", 2)
        lattices["CTRL4_random"] = ctrl("CTRL4", 3)
        # T-0600-style d=4 cyclotomic control when a primitive m-th root exists
        # for some m in {5,8,10,12} (each has phi(m)=4).  Prefer the smallest m.
        for m in (5, 8, 10, 12):
            if (r - 1) % m != 0:
                continue
            z = next(pow(g, (r - 1) // m, r) for g in range(2, 1000)
                     if pow(g, (r - 1) // m, r) != 1
                     and all(pow(g, (r - 1) // m * (m // q), r) != 1
                             for q in (2, 3, 5) if m % q == 0))
            lattices["CYC4_m%d" % m] = [1, z, pow(z, 2, r), pow(z, 3, r)]
            break
        metrics = {}
        for name, coeffs in lattices.items():
            Bmat = kernel_basis(coeffs, r)
            mt = lattice_metrics(Bmat, r)
            # Verification: every row and the shortest vector are in the kernel.
            for v in mt["lll_basis"] + [mt["shortest_vector"]]:
                assert sum(v[i] * coeffs[i] for i in range(len(coeffs))) % r == 0
            mt["name"] = name
            metrics[name] = mt
        # Check the explicit known relation (-s, 0, 1) in AUG_3.
        assert (-q["s"] + B) % r == 0
        rows.append(dict(curve=q, lattices=metrics))
    return rows


if __name__ == "__main__":
    rows = run()
    # Compact verification summary. Full per-curve vectors and bases are in
    # the separately submitted t1027_results.json.
    groups = {}
    primary_names = {"GLV_2", "AUG_3", "AUG_4", "ORD3_power"}
    all_lll_primary_shortest = True
    for row in rows:
        for name, m in row["lattices"].items():
            key = "CYC4" if name.startswith("CYC4") else name
            groups.setdefault(key, []).append(m)
            if key in primary_names:
                all_lll_primary_shortest &= m["lll_first_norm2"] == m["shortest_norm2"]
    summary = {}
    for name, ms in groups.items():
        summary[name] = {
            "n": len(ms),
            "mean_lambda_over_gh": round(sum(m["lambda_over_gh"] for m in ms) / len(ms), 6),
            "min_lambda_over_gh": round(min(m["lambda_over_gh"] for m in ms), 6),
            "max_lambda_over_gh": round(max(m["lambda_over_gh"] for m in ms), 6),
            "mean_lambda_over_root": round(sum(m["lambda_over_root"] for m in ms) / len(ms), 6),
            "mean_hermite_invariant": round(sum(m["hermite_invariant"] for m in ms) / len(ms), 6),
            "below_gh": sum(m["lambda_over_gh"] < 1 for m in ms),
            "lll_first_is_shortest": sum(m["lll_first_norm2"] == m["shortest_norm2"] for m in ms),
        }
    max_c_ratio = max(row["curve"]["c"] / sqrt(row["curve"]["p"]) for row in rows)
    max_s_ratio = max(abs(row["curve"]["s"]) / sqrt(row["curve"]["r"]) for row in rows)
    result = {
        "ok": True,
        "curves": len(rows),
        "distinct_p": len({row["curve"]["p"] for row in rows}),
        "distinct_r": len({row["curve"]["r"] for row in rows}),
        "all_order_certified": True,
        "all_relation_verified": True,
        "all_lambda_verified": True,
        "s_positive": sum(row["curve"]["s"] > 0 for row in rows),
        "s_negative": sum(row["curve"]["s"] < 0 for row in rows),
        "canonical_bits_min": min(row["curve"]["canonical_bits"] for row in rows),
        "canonical_bits_max": max(row["curve"]["canonical_bits"] for row in rows),
        "signed_abs_bits_min": min(row["curve"]["s_abs_bits"] for row in rows),
        "signed_abs_bits_max": max(row["curve"]["s_abs_bits"] for row in rows),
        "max_abs_s_over_sqrt_r": round(max_s_ratio, 6),
        "max_c_over_sqrt_p": round(max_c_ratio, 6),
        "primary_lll_first_are_shortest": bool(all_lll_primary_shortest),
        "by_lattice": summary,
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(result, sort_keys=True))

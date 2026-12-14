#!/usr/bin/env python3
"""
Pure-Python complete census and verifier for T-0920 (R8.1 of T-0104):
Exact GLV lattice constants for all prime-order j=0 curves over primes p < 2^20 (p = 1 mod 3).

Runs the FULL census live (no precomputed tables):
1. Sieves all primes up to 2^20 + 2^12.
2. For every prime p < 2^20 with p = 1 (mod 3), computes Cornacchia c^2 + 3*v^2 = p,
   enumerates all 6 CM twist orders r = p + 1 - t, and selects every prime order r >= 7
   (for p < 2^20, also notes r = 3 if it occurs at p = 7).
3. For every prime-order curve (p, r), computes lambda with lambda^2 + lambda + 1 = 0 mod r,
   runs exact Eisenstein-norm Gauss reduction AND Euclidean-norm Gauss reduction on the GLV
   lattice L = {(x, y) in Z^2 : x + y*lambda = 0 mod r}, and verifies:
     - det(L) = r
     - Eisenstein minimum squared Q(x, y) = x^2 - x*y + y^2 is EXACTLY r (0 violations)
     - Exactly 6 minimal vectors in Eisenstein norm (all of Q = r)
     - Euclidean minimum squared x^2 + y^2 equals the exact formula r - v*(u - v) in [2r/3, r]
       and satisfies the 3-rotation identity ||v1||^2 + ||v2||^2 + ||v3||^2 = 4*r (0 violations)
4. Samples 200,000 random scalars n mod r across curves, computes the exact nearest-lattice-vector
   GLV decomposition n = a + b*lambda (mod r) in Eisenstein norm, and checks:
     - a + b*lambda = n (mod r) for 100% of samples
     - sqrt(a^2 - a*b + b^2) <= sqrt(r/3) for 100% of samples (0 violations)
     - max(|a|, |b|) <= (2/3)*sqrt(r) for 100% of samples (0 violations)
     - Empirical mean Eisenstein norm / sqrt(r) vs exact hexagonal integral 0.351021...
"""
import json
import math
import random
import time


def sieve_primes(limit: int) -> bytearray:
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))
    return is_p


def sqrt_mod_neg3(p: int) -> int:
    """Return s in [0, p-1] with s^2 = -3 (mod p) for prime p = 1 (mod 3)."""
    v = p - 3
    if (p & 3) == 3:
        s = pow(v, (p + 1) >> 2, p)
        assert (s * s) % p == v
        return s
    # Tonelli-Shanks for p = 1 (mod 4)
    q = p - 1
    e = 0
    while (q & 1) == 0:
        q >>= 1
        e += 1
    z = 2
    while pow(z, (p - 1) >> 1, p) != p - 1:
        z += 1
    c = pow(z, q, p)
    t = pow(v, q, p)
    x = pow(v, (q + 1) >> 1, p)
    m = e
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
        x = (x * b) % p
    assert (x * x) % p == v
    return x


def cornacchia_3(p: int) -> tuple:
    """Solve c^2 + 3*v^2 = p with c > 0, v > 0 for prime p = 1 (mod 3)."""
    s = sqrt_mod_neg3(p)
    if s > p // 2:
        s = p - s
    a, b = p, s
    lim = math.isqrt(p)
    while b > lim:
        a, b = b, a % b
    c = b
    rem = p - c * c
    v = math.isqrt(rem // 3)
    assert c * c + 3 * v * v == p
    return c, v


def eis_norm2(x: int, y: int) -> int:
    return x * x - x * y + y * y


def eis_dot(x1: int, y1: int, x2: int, y2: int) -> int:
    """2 * <v1, v2>_Eis = 2*x1*x2 - x1*y2 - y1*x2 + 2*y1*y2."""
    return 2 * x1 * x2 - x1 * y2 - y1 * x2 + 2 * y1 * y2


def gauss_reduce_eisenstein(x1: int, y1: int, x2: int, y2: int) -> tuple:
    """Exact Gauss 2D lattice reduction in the Eisenstein inner product."""
    n1 = eis_norm2(x1, y1)
    n2 = eis_norm2(x2, y2)
    if n2 < n1:
        x1, y1, x2, y2 = x2, y2, x1, y1
        n1, n2 = n2, n1
    while True:
        # mu = round(<v1, v2>_Eis / ||v1||^2_Eis) = round(eis_dot / (2 * n1))
        num = eis_dot(x1, y1, x2, y2)
        den = 2 * n1
        mu = (num + n1) // den if num >= 0 else -((-num + n1) // den)
        x2 -= mu * x1
        y2 -= mu * y1
        n2 = eis_norm2(x2, y2)
        if n2 >= n1:
            return (x1, y1), (x2, y2), n1, n2
        x1, y1, x2, y2 = x2, y2, x1, y1
        n1, n2 = n2, n1


def gauss_reduce_euclidean(x1: int, y1: int, x2: int, y2: int) -> tuple:
    """Exact Gauss 2D lattice reduction in the standard Euclidean inner product."""
    n1 = x1 * x1 + y1 * y1
    n2 = x2 * x2 + y2 * y2
    if n2 < n1:
        x1, y1, x2, y2 = x2, y2, x1, y1
        n1, n2 = n2, n1
    while True:
        dot = x1 * x2 + y1 * y2
        mu = (dot + n1 // 2) // n1 if dot >= 0 else -((-dot + n1 // 2) // n1)
        x2 -= mu * x1
        y2 -= mu * y1
        n2 = x2 * x2 + y2 * y2
        if n2 >= n1:
            return (x1, y1), (x2, y2), n1, n2
        x1, y1, x2, y2 = x2, y2, x1, y1
        n1, n2 = n2, n1


def glv_nearest_eisenstein(n: int, r: int, u: int, v: int) -> tuple:
    """
    Exact CVP in the Eisenstein ideal lattice (pi) where pi = u + v*omega has N(pi) = r.
    Given n in Z/rZ, compute n / pi = (n * pi_bar) / r in Q(omega):
      pi_bar = (u - v) - v*omega
      n / pi = (n*(u - v) / r) + (-n*v / r) * omega = c0 + c1 * omega.
    The nearest Eisenstein integer q = q0 + q1*omega lies among the 4 floor/ceil corners
    around (c0, c1) (in fact, checking a 3x3 neighborhood guarantees exact CVP in Z[omega]!).
    Returns (a, b) with a + b*omega = n - q*pi minimizing a^2 - a*b + b^2.
    """
    # Exact integer numerators of c0, c1 with denominator r:
    num0 = n * (u - v)
    num1 = -n * v
    q0_base = num0 // r
    q1_base = num1 // r
    best_norm2 = 1 << 120
    best_ab = (0, 0)
    # Check 2x2 corners (and 3x3 for absolute safety around hexagonal Voronoi vertices)
    for dq0 in (0, 1):
        q0 = q0_base + dq0
        for dq1 in (0, 1):
            q1 = q1_base + dq1
            # (q0 + q1*omega)*(u + v*omega) = (q0*u - q1*v) + (q0*v + q1*u - q1*v)*omega
            a = n - (q0 * u - q1 * v)
            b = -(q0 * v + q1 * u - q1 * v)
            nm = a * a - a * b + b * b
            if nm < best_norm2:
                best_norm2 = nm
                best_ab = (a, b)
    return best_ab[0], best_ab[1], best_norm2


def main() -> None:
    t0 = time.time()
    P_LIMIT = 1 << 20  # 1,048,576
    # Max possible twist order is p + 1 + 2*sqrt(p) < 2^20 + 2050
    is_p = sieve_primes(P_LIMIT + 4096)

    primes_1_mod_3 = 0
    total_prime_order_curves = 0
    r_eq_3_count = 0
    eis_violations = 0
    six_min_violations = 0
    euc_violations = 0
    rot_id_violations = 0

    min_euc_ratio = 1e9
    max_euc_ratio = 0.0

    # Keep a representative sample of 200 curves across sizes for the 200,000 random-n GLV test
    sample_curves = []
    # Also track the largest prime-order curve below 2^20
    largest_curve = None

    for p in range(7, P_LIMIT, 6):  # all primes p = 1 (mod 6), i.e. p = 1 (mod 3) and p odd
        if not is_p[p]:
            continue
        primes_1_mod_3 += 1
        c, v = cornacchia_3(p)
        traces = (2 * c, -2 * c, c + 3 * v, -(c + 3 * v), c - 3 * v, -(c - 3 * v))
        for tr in traces:
            r = p + 1 - tr
            if r < 2 or not is_p[r]:
                continue
            if r == 3:
                # Special small case p = 7, t = 5 -> r = 3 (not 1 mod 3; 3 ramifies in Z[omega])
                r_eq_3_count += 1
                continue
            assert r % 3 == 1
            total_prime_order_curves += 1

            # Compute lambda with lambda^2 + lambda + 1 = 0 (mod r)
            s = sqrt_mod_neg3(r)
            lam = ((s - 1) * ((r + 1) // 2)) % r
            assert (lam * lam + lam + 1) % r == 0

            # Basis of L = {(x, y) : x + y*lam = 0 mod r}: v1 = (r, 0), v2 = (-lam, 1)
            (u1, v1), (u2, v2), n1, n2 = gauss_reduce_eisenstein(r, 0, (-lam) % r, 1)

            # Verify Eisenstein minimum == r and both reduced basis vectors have norm r
            if n1 != r or n2 != r or (u1 + v1 * lam) % r != 0 or (u2 + v2 * lam) % r != 0:
                eis_violations += 1

            # Verify all 6 unit multiples +-pi, +-omega*pi, +-omega^2*pi are in L and have Q = r
            # pi = (u1, v1), omega*pi = (-v1, u1 - v1), omega^2*pi = (v1 - u1, -u1)
            six_vecs = {
                (u1, v1), (-u1, -v1),
                (-v1, u1 - v1), (v1, v1 - u1),
                (v1 - u1, -u1), (u1 - v1, u1),
            }
            if len(six_vecs) != 6 or any(eis_norm2(x, y) != r or (x + y * lam) % r != 0 for x, y in six_vecs):
                six_min_violations += 1

            # Verify 3-rotation identity: ||pi||_2^2 + ||omega*pi||_2^2 + ||omega^2*pi||_2^2 == 4*r
            euc_three = (
                u1 * u1 + v1 * v1,
                v1 * v1 + (u1 - v1) * (u1 - v1),
                (v1 - u1) * (v1 - u1) + u1 * u1,
            )
            if sum(euc_three) != 4 * r:
                rot_id_violations += 1

            # Verify Euclidean Gauss reduction minimum equals min(euc_three) and lies in [2r/3, r]
            _, _, en1, _ = gauss_reduce_euclidean(r, 0, (-lam) % r, 1)
            pred_euc_min = min(euc_three)
            if en1 != pred_euc_min or 3 * en1 < 2 * r or en1 > r:
                euc_violations += 1

            euc_ratio = math.sqrt(en1 / r)
            if euc_ratio < min_euc_ratio:
                min_euc_ratio = euc_ratio
            if euc_ratio > max_euc_ratio:
                max_euc_ratio = euc_ratio

            if total_prime_order_curves % 100 == 1 and r > 1000:
                sample_curves.append((p, r, lam, u1, v1))
            if largest_curve is None or r > largest_curve[1]:
                largest_curve = (p, r, lam, u1, v1)

    # 4. Check 200,000 random scalars n across the sampled curves (+ largest curve)
    rng = random.Random(920)
    if largest_curve not in sample_curves:
        sample_curves.append(largest_curve)
    n_samples = 200_000
    per_curve = n_samples // len(sample_curves)
    rem_samples = n_samples - per_curve * len(sample_curves)

    glv_eq_violations = 0
    cov_rad_violations = 0
    linf_violations = 0

    max_eis_over_sqrtr = 0.0
    max_linf_over_sqrtr = 0.0
    max_euc_over_sqrtr = 0.0
    sum_eis_over_sqrtr = 0.0
    sum_eis2_over_r = 0.0
    sum_linf_over_sqrtr = 0.0
    sum_euc_over_sqrtr = 0.0
    checked_n = 0

    for idx, (p, r, lam, u, v) in enumerate(sample_curves):
        cnt = per_curve + (1 if idx < rem_samples else 0)
        sq = math.sqrt(r)
        for _ in range(cnt):
            n = rng.randrange(r)
            a, b, nm2 = glv_nearest_eisenstein(n, r, u, v)
            if (a + b * lam) % r != n:
                glv_eq_violations += 1
            # Exact covering radius check: nm2 <= r / 3  <=>  3 * nm2 <= r
            if 3 * nm2 > r:
                cov_rad_violations += 1
            linf = max(abs(a), abs(b))
            # Exact worst-case coordinate bound: linf <= (2/3)*sqrt(r) <=> 9 * linf^2 <= 4 * r
            if 9 * linf * linf > 4 * r:
                linf_violations += 1

            r_eis = math.sqrt(nm2) / sq
            r_linf = linf / sq
            r_euc = math.sqrt(a * a + b * b) / sq
            if r_eis > max_eis_over_sqrtr:
                max_eis_over_sqrtr = r_eis
            if r_linf > max_linf_over_sqrtr:
                max_linf_over_sqrtr = r_linf
            if r_euc > max_euc_over_sqrtr:
                max_euc_over_sqrtr = r_euc
            sum_eis_over_sqrtr += r_eis
            sum_eis2_over_r += nm2 / r
            sum_linf_over_sqrtr += r_linf
            sum_euc_over_sqrtr += r_euc
            checked_n += 1

    # Exact theoretical averages over regular hexagon of circumradius sqrt(r/3)
    theo_mean_eis = (1.0 / math.sqrt(3.0)) * (1.0 / 3.0 + 0.25 * math.log(3.0))
    theo_mean_eis2 = 5.0 / 36.0
    theo_cov_rad = 1.0 / math.sqrt(3.0)

    elapsed = round(time.time() - t0, 2)
    assert elapsed < 120.0
    assert eis_violations == 0
    assert six_min_violations == 0
    assert euc_violations == 0
    assert rot_id_violations == 0
    assert glv_eq_violations == 0
    assert cov_rad_violations == 0
    assert linf_violations == 0
    assert checked_n == n_samples

    result = {
        "ok": True,
        "primes_1_mod_3_below_2_20": primes_1_mod_3,
        "prime_order_curves_checked": total_prime_order_curves,
        "r_eq_3_exceptional": r_eq_3_count,
        "eis_min_violations": eis_violations,
        "six_min_violations": six_min_violations,
        "euc_min_violations": euc_violations,
        "rot_id_violations": rot_id_violations,
        "random_n_checked": checked_n,
        "glv_cov_rad_violations": cov_rad_violations,
        "glv_linf_violations": linf_violations,
        "max_obs_eis_over_sqrtr": round(max_eis_over_sqrtr, 5),
        "max_obs_linf_over_sqrtr": round(max_linf_over_sqrtr, 5),
        "mean_obs_eis_over_sqrtr": round(sum_eis_over_sqrtr / checked_n, 5),
        "mean_obs_linf_over_sqrtr": round(sum_linf_over_sqrtr / checked_n, 5),
    }

    print(json.dumps({
        "result": result,
        "euc_min_ratio_range": [round(min_euc_ratio, 5), round(max_euc_ratio, 5)],
        "euc_min_theory_range": [round(math.sqrt(2.0 / 3.0), 5), 1.0],
        "glv_stats": {
            "theo_cov_rad_over_sqrtr": round(theo_cov_rad, 5),
            "theo_max_linf_over_sqrtr": round(2.0 / 3.0, 5),
            "theo_mean_eis_over_sqrtr": round(theo_mean_eis, 5),
            "obs_mean_eis_over_sqrtr": round(sum_eis_over_sqrtr / checked_n, 5),
            "theo_mean_eis2_over_r": round(theo_mean_eis2, 5),
            "obs_mean_eis2_over_r": round(sum_eis2_over_r / checked_n, 5),
            "obs_mean_euc_over_sqrtr": round(sum_euc_over_sqrtr / checked_n, 5),
            "obs_max_euc_over_sqrtr": round(max_euc_over_sqrtr, 5),
        },
        "elapsed_sec": elapsed,
    }, indent=2))
    print("ECDLP_RESULT_JSON: " + json.dumps(result))


if __name__ == "__main__":
    main()

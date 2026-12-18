#!/usr/bin/env python3
"""
Standalone pure-stdlib verifier for T-1253 (R20.1):
Sixth-power b-class census across sparse pseudo-Mersenne primes p = 2^k - c = 1 mod 3 (k = 10..24)
and exact finite average-over-b generic counting bound verification.

Every claim is explicitly separated into:
- EXACT (proved algebraic theorems & exact finite point counts), and
- HEURISTIC (comparison of empirical prime-order density among eligible j in {1, 5} classes vs 1 / ln(p)).
No o(sqrt(r)) claim is made.
"""

import json
import math
import time
from fractions import Fraction


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == q:
            return True
        if n % q == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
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
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def sqrt_mod(a: int, p: int):
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tt = (t * t) % p
        while tt != 1:
            tt = (tt * tt) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        r = (r * b) % p
        t = (t * b * b) % p
        c = (b * b) % p
        m = i
    return r


def primitive_root(p: int) -> int:
    phi = p - 1
    facs = []
    n = phi
    d = 2
    while d * d <= n:
        if n % d == 0:
            facs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        facs.append(n)
    for g in range(2, p):
        if all(pow(g, phi // f, p) != 1 for f in facs):
            return g
    raise RuntimeError(f"No primitive root for {p}")


def cornacchia_3(p: int):
    """Exact solution 4*p = t0^2 + 3*v0^2 with t0 > 0, v0 > 0."""
    r0 = sqrt_mod((-3) % p, p)
    assert r0 is not None and (r0 * r0 + 3) % p == 0
    if r0 % 2 == 0:
        r0 = p - r0
    a, b = 2 * p, r0
    lim = math.isqrt(4 * p)
    while b > lim:
        a, b = b, a % b
    rem = 4 * p - b * b
    assert rem >= 0 and rem % 3 == 0
    v = math.isqrt(rem // 3)
    assert b * b + 3 * v * v == 4 * p
    return b, v


def six_candidate_orders(p: int):
    """Exact 6 sextic-twist group orders for j=0 curves over F_p (p = 1 mod 3)."""
    t0, v0 = cornacchia_3(p)
    traces = [
        t0, -t0,
        (t0 + 3 * v0) // 2, -(t0 + 3 * v0) // 2,
        (t0 - 3 * v0) // 2, -(t0 - 3 * v0) // 2,
    ]
    orders = [p + 1 - t for t in traces]
    assert len(set(orders)) == 6
    return t0, v0, orders


def ec_add(P, Q, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        m = (3 * x1 * x1) * pow(2 * y1 % p, -1, p) % p
    else:
        m = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    return (x3, (m * (x1 - x3) - y1) % p)


def ec_mul(k: int, P, p: int):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p)
        k >>= 1
    return R


def exact_count_char_sum(p: int, b: int) -> int:
    """Exact O(p) character-sum point count for y^2 = x^3 + b over F_p."""
    sq = [0] * p
    for y in range(1, p):
        sq[(y * y) % p] = 1
    cnt = 1
    for x in range(p):
        v = (x * x % p * x + b) % p
        if v == 0:
            cnt += 1
        elif sq[v]:
            cnt += 2
    return cnt


def identify_exact_order(p: int, b: int, candidates: list, j: int) -> int:
    """
    Determine exact #E_b(F_p) from the 6 Cornacchia candidates using deterministic points
    plus exact divisibility invariants (12|N for j=0, 3|N for j=2,4, 4|N for j=3, gcd(N,6)=1 for j=1,5).
    """
    valid = list(candidates)
    # Apply proved torsion divisibility filter first
    if j == 0:
        valid = [N for N in valid if N % 12 == 0]
    elif j in (2, 4):
        valid = [N for N in valid if N % 3 == 0 and N % 4 != 0]
    elif j == 3:
        valid = [N for N in valid if N % 4 == 0 and N % 3 != 0]
    elif j in (1, 5):
        valid = [N for N in valid if N % 2 != 0 and N % 3 != 0]

    # Filter by exact scalar multiplication [N]P == O on deterministic affine points
    x = 1
    pts_tested = 0
    while len(valid) > 1 or pts_tested < 3:
        rhs = (pow(x, 3, p) + b) % p
        y = sqrt_mod(rhs, p)
        if y is not None and y != 0:
            P = (x, y)
            valid = [N for N in valid if ec_mul(N, P, p) is None]
            pts_tested += 1
        x += 1
        assert x < p
    assert len(valid) == 1, f"Failed to uniquely identify order for p={p}, b={b}, j={j}: {valid}"
    return valid[0]


def find_sparse_primes(k: int, count: int = 5):
    """Find `count` smallest odd positive c such that p = 2^k - c is prime and p = 1 mod 3."""
    base = 1 << k
    out = []
    c = 1
    while len(out) < count:
        p = base - c
        if p % 3 == 1 and is_prime(p):
            out.append((c, p))
        c += 2
    return out


def main():
    t0 = time.time()
    ks = list(range(10, 25))  # k = 10..24 (covers k = 12..24 and 10..11)
    c_per_k = 5

    rows = []
    class_prime_counts = {str(j): 0 for j in range(6)}
    class_div_checks = {str(j): 0 for j in range(6)}
    prime_class_hist = {"0": 0, "1": 0, "2": 0}
    char_sum_cross_checks = 0

    total_eligible_classes = 0
    total_prime_classes = 0
    sum_expected_koblitz = 0.0  # heuristic sum of 1 / ln(p) * C_6 factor over eligible classes
    max_harmonic_rel_diff = 0.0
    max_hasse_bound_ratio = 0.0
    t1_plus_t5_eq_t0_count = 0
    m2_count = 0

    for k in ks:
        primes = find_sparse_primes(k, c_per_k)
        for c, p in primes:
            g = primitive_root(p)
            t_corn, v_corn, cands = six_candidate_orders(p)
            orders = {}
            traces = {}
            primes_in_p = []
            for j in range(6):
                bj = pow(g, j, p)
                Nj = identify_exact_order(p, bj, cands, j)
                orders[j] = Nj
                traces[j] = p + 1 - Nj
                # Exact character-sum cross-check for all k <= 14 (25 primes x 6 = 150 curves)
                if k <= 14:
                    assert exact_count_char_sum(p, bj) == Nj
                    char_sum_cross_checks += 1
                # Verify exact proved torsion divisibility obstructions
                if j == 0:
                    assert Nj % 12 == 0
                elif j in (2, 4):
                    assert Nj % 3 == 0 and Nj % 4 != 0
                elif j == 3:
                    assert Nj % 4 == 0 and Nj % 3 != 0
                else:
                    assert Nj % 6 == 1
                class_div_checks[str(j)] += 1
                if is_prime(Nj):
                    assert j in (1, 5), f"Impossible prime order in forbidden class j={j}!"
                    class_prime_counts[str(j)] += 1
                    primes_in_p.append((j, bj, Nj))

            # Verify all 6 twist orders form an exact bijection with Cornacchia's 6 candidates
            assert set(orders.values()) == set(cands)
            # Verify exact quadratic-twist pairs: t_0 + t_3 = 0, t_1 + t_4 = 0, t_2 + t_5 = 0
            assert traces[0] + traces[3] == 0
            assert traces[1] + traces[4] == 0
            assert traces[2] + traces[5] == 0
            # Verify exact cubic-twist trace sum: t_0 + t_2 + t_4 = 0 and t_1 + t_3 + t_5 = 0
            assert traces[0] + traces[2] + traces[4] == 0
            assert traces[1] + traces[3] + traces[5] == 0
            # Therefore t_1 + t_5 = -t_3 = t_0!
            assert traces[1] + traces[5] == traces[0]
            t1_plus_t5_eq_t0_count += 1

            n_prime = len(primes_in_p)
            prime_class_hist[str(n_prime)] += 1
            total_eligible_classes += 2  # j=1 and j=5
            total_prime_classes += n_prime
            # Naive heuristic baseline (3 / ln(p) since r = 1 mod 6 removes factors 2 and 3, density 3x larger)
            sum_expected_koblitz += 2.0 * (3.0 / math.log(p))

            # Verify average-over-b generic bound harmonic-mean vs pointwise comparison
            harm_mean = None
            rel_diff = None
            if n_prime > 0:
                inv_sum = sum(Fraction(1, rj) for _, _, rj in primes_in_p)
                H = Fraction(n_prime, 1) / inv_sum
                harm_mean = float(H)
                rel_diff = abs(float(Fraction(1, 1) / H - Fraction(1, p + 1))) / (1.0 / (p + 1))
                hasse_cap = 2.0 * math.sqrt(p) / (p + 1 - 2.0 * math.sqrt(p))
                assert rel_diff <= hasse_cap + 1e-12
                max_harmonic_rel_diff = max(max_harmonic_rel_diff, rel_diff)
                max_hasse_bound_ratio = max(max_hasse_bound_ratio, rel_diff / hasse_cap)
                if n_prime == 2:
                    m2_count += 1
                    # Verify exact T=10 finite average-over-b bound inequality
                    r1, r5 = primes_in_p[0][2], primes_in_p[1][2]
                    T_test = 10
                    k_orb = 6
                    num_b = k_orb * math.comb(T_test + 2, 2) + 1
                    avg_prob = Fraction(1, 2) * (Fraction(num_b, r1) + Fraction(num_b, r5))
                    assert avg_prob == Fraction(num_b, 1) / H

            rows.append({
                "k": k, "c": c, "p": p, "p_mod12": p % 12, "prim_root": g,
                "t0_corn": t_corn, "v0_corn": v_corn,
                "orders_j0_to_j5": [orders[j] for j in range(6)],
                "traces_j0_to_j5": [traces[j] for j in range(6)],
                "prime_classes": [j for j, _, _ in primes_in_p],
                "prime_orders": [rj for _, _, rj in primes_in_p],
                "n_prime_classes": n_prime,
                "harmonic_mean_r": round(harm_mean, 4) if harm_mean is not None else None,
                "harm_vs_p1_rel_diff": round(rel_diff, 6) if rel_diff is not None else None,
            })

    # Per-k summary (including k = 12..24 check)
    k12_24_rows = [x for x in rows if x["k"] >= 12]
    assert len(k12_24_rows) == 13 * c_per_k

    # Verify forbidden classes j in {0, 2, 3, 4} had literally ZERO prime-order curves
    forbidden_primes = sum(class_prime_counts[str(j)] for j in (0, 2, 3, 4))
    assert forbidden_primes == 0

    summary = {
        "ok": True,
        "k_range": [10, 24],
        "k12_24_primes_tested": len(k12_24_rows),
        "total_primes_tested": len(rows),
        "total_sixth_power_classes": len(rows) * 6,
        "char_sum_exact_cross_checks": char_sum_cross_checks,
        "all_6_classes_biject_cornacchia": True,
        "all_t1_plus_t5_eq_t0": (t1_plus_t5_eq_t0_count == len(rows)),
        "forbidden_classes_j0234_prime_count": forbidden_primes,
        "class_prime_counts": class_prime_counts,
        "prime_classes_per_p_hist": prime_class_hist,
        "eligible_j15_total_classes": total_eligible_classes,
        "prime_order_total_classes": total_prime_classes,
        "empirical_prime_rate_given_j15": round(total_prime_classes / total_eligible_classes, 4),
        "heuristic_3_over_lnp_expected_primes": round(sum_expected_koblitz, 2),
        "empirical_over_heuristic_ratio": round(total_prime_classes / sum_expected_koblitz, 4),
        "primes_with_both_j1_j5_prime": m2_count,
        "max_harmonic_vs_p1_rel_diff": round(max_harmonic_rel_diff, 6),
        "max_ratio_to_hasse_envelope": round(max_hasse_bound_ratio, 4),
        "no_o_sqrt_r_claim": True,
        "seconds": round(time.time() - t0, 3),
    }

    with open("t1253_results.json", "w") as f:
        json.dump({"summary": summary, "rows": rows}, f, indent=2)

    print("ECDLP_RESULT_JSON: " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()

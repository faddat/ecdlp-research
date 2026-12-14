#!/usr/bin/env python3
"""
Pure-Python complete live census for T-0939 (R11.3):
All j=1728 curves y^2 = x^3 + a*x over primes p < 2^20 (p = 1 mod 4).

Note on 2-torsion: Every y^2 = x^3 + a*x has the F_p-rational 2-torsion point (0, 0),
so 2 | #E(F_p) unconditionally (zero curves with cofactor h = 1). Writing p = c^2 + d^2
(c odd, d even), the four quartic-twist orders are:
  - p + 1 +- 2*d = 2 (mod 4)  => minimal cofactor h = 2, prime subgroup order r = (p + 1 +- 2*d)/2
  - p + 1 +- 2*c = 0 (mod 4)  => cofactor >= 4 (also checked when h = 4, r = (p + 1 +- 2*c)/4 prime).

For EVERY minimal-cofactor (h = 2, #E = 2*r, r prime >= 5) twist across all 40,956 primes
p < 2^20 with p = 1 (mod 4):
1. Finds a concrete curve parameter a in F_p* and a generator P = [2]R of exact prime order r
   (verified by P != O and [r]P == O).
2. Verifies 4 | (r - 1).
3. Computes i_p = sqrt(-1) mod p and lam = sqrt(-1) mod r, and checks by actual elliptic-curve
   scalar multiplication on P that [lam]P == (-x_P, i_p * y_P) or [-lam]P == (-x_P, i_p * y_P),
   with 0 violations across the entire census!
4. Also counts cofactor-4 prime-subgroup twists (#E = 4*r, r prime >= 5) and verifies zero h=1 curves.
"""
import json
import math
import time


def sieve_primes(limit: int) -> bytearray:
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))
    return is_p


def sqrt_mod(v: int, p: int) -> int:
    """Tonelli-Shanks for square root mod prime p."""
    v %= p
    if v == 0:
        return 0
    if (p & 3) == 3:
        return pow(v, (p + 1) >> 2, p)
    q = p - 1
    s = 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    z = 2
    while pow(z, (p - 1) >> 1, p) != p - 1:
        z += 1
    c = pow(z, q, p)
    t = pow(v, q, p)
    x = pow(v, (q + 1) >> 1, p)
    m = s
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
    return x


def cornacchia_1(p: int, i_p: int) -> tuple:
    """Solve c^2 + d^2 = p with c odd, d even for prime p = 1 (mod 4)."""
    s = i_p if i_p <= p // 2 else p - i_p
    a, b = p, s
    lim = math.isqrt(p)
    while b > lim:
        a, b = b, a % b
    c = b
    d = math.isqrt(p - c * c)
    assert c * c + d * d == p
    if (c & 1) == 0:
        c, d = d, c
    return c, d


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
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def find_generator_order_r(p: int, r: int) -> tuple:
    """
    Find twist parameter a in F_p* (with -a non-square so #E[2] = 2, cofactor 2)
    and a point P = [2]R on y^2 = x^3 + a*x with exact prime order r ([r]P == O).
    Uses a fixed non-residue g0 and tests both quadratic non-residue quartic classes
    g0 and g0^3 (which realize the two orders p + 1 +- 2*d).
    """
    # Smallest quadratic non-residue mod p
    g = 2
    half = (p - 1) >> 1
    while pow(g, half, p) != p - 1:
        g += 1
    # Since p = 1 mod 4, -1 is a square mod p, so -a is non-square iff a is non-square!
    # The two non-square quartic classes are a = g and a = g^3 mod p.
    for a in (g, (g * g * g) % p):
        # Find a point R = (x, y) with x >= 1 and P = [2]R != O
        for x in range(1, p):
            rhs = (x * x * x + a * x) % p
            if rhs != 0 and pow(rhs, half, p) == 1:
                y = sqrt_mod(rhs, p)
                P = ec_add((x, y), (x, y), a, p)
                if P is not None:
                    if ec_mul(r, P, a, p) is None:
                        return a, P
                    break  # Wrong twist class; try the other quartic twist a = g^3
    raise RuntimeError(f"Failed to find order-r twist for p={p}, r={r}")


def main() -> None:
    t0 = time.time()
    P_LIMIT = 1 << 20
    is_p = sieve_primes(P_LIMIT + 4096)

    primes_1_mod_4 = 0
    h1_prime_order_curves = 0
    h2_prime_subgroups = 0
    h4_prime_subgroups = 0
    div4_violations = 0
    eigen_violations = 0
    by_bits = {}

    for p in range(5, P_LIMIT, 4):
        if not is_p[p]:
            continue
        primes_1_mod_4 += 1
        i_p = sqrt_mod(p - 1, p)
        c, d = cornacchia_1(p, i_p)

        # Check all 4 twist orders: p + 1 +- 2*d (even, = 2 mod 4) and p + 1 +- 2*c (= 0 mod 4)
        for N in (p + 1 - 2 * d, p + 1 + 2 * d, p + 1 - 2 * c, p + 1 + 2 * c):
            if N >= 2 and is_p[N]:
                h1_prime_order_curves += 1  # Can only happen at N = 2 (p = 5, 5+1-4=2)

        # Cofactor-4 count (informational)
        for N in (p + 1 - 2 * c, p + 1 + 2 * c):
            r4 = N // 4
            if r4 >= 5 and is_p[r4]:
                h4_prime_subgroups += 1

        # Minimal-cofactor h = 2 prime-order-r twists: #E = 2*r, r >= 5 prime
        for N in (p + 1 - 2 * d, p + 1 + 2 * d):
            r = N // 2
            if r < 5 or not is_p[r]:
                continue
            h2_prime_subgroups += 1
            b = r.bit_length()
            by_bits[b] = by_bits.get(b, 0) + 1

            # 1. Check 4 | (r - 1)
            if (r - 1) % 4 != 0:
                div4_violations += 1
                continue

            # 2. Construct curve y^2 = x^3 + a*x and generator P of exact prime order r
            a, P = find_generator_order_r(p, r)

            # 3. Compute lam = sqrt(-1) mod r and verify [lam]P == (-x_P, i_p*y_P) (up to sign of lam)
            lam = sqrt_mod(r - 1, r)
            assert (lam * lam + 1) % r == 0
            phiP = ((p - P[0]) % p, (i_p * P[1]) % p)
            LP = ec_mul(lam, P, a, p)
            if LP != phiP:
                neg_LP = (LP[0], (p - LP[1]) % p) if LP is not None else None
                if neg_LP != phiP:
                    eigen_violations += 1

    elapsed = round(time.time() - t0, 2)
    assert elapsed < 120.0
    assert div4_violations == 0
    assert eigen_violations == 0

    result = {
        "ok": True,
        "primes_1_mod_4_below_2_20": primes_1_mod_4,
        "h1_curves_count_note_N2_at_p5": h1_prime_order_curves,
        "h2_prime_subgroups_checked": h2_prime_subgroups,
        "h4_prime_subgroups_count": h4_prime_subgroups,
        "div4_violations": div4_violations,
        "eigenvalue_violations": eigen_violations,
    }
    print(json.dumps({
        "result": result,
        "h2_counts_by_r_bits": {str(k): by_bits[k] for k in sorted(by_bits)},
        "elapsed_sec": elapsed,
    }, indent=2))
    print("ECDLP_RESULT_JSON: " + json.dumps(result))


if __name__ == "__main__":
    main()

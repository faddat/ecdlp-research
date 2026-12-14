#!/usr/bin/env python3
"""
T-0890 Numerical Cross-Check (< 1s, zero external dependencies):
Independently verifies the Lean 4 theorems of MuSexticExceptional.lean against:
  1. ALL primes r < 1000 (exhaustive check of all roots lam of x^2 + x + 1 = 0 mod r):
       - mu = 1 + 2*lam satisfies mu^2 = -3 (mod r) and mu^6 = -27 (mod r)
       - mu in {1, -1, lam, -lam, lam^2, -lam^2} iff r == 7
       - mu == 0 (mod r) iff r == 3
       - mu^6 == -1 (mod r) iff r == 13
  2. ALL prime-order j=0 curves y^2 = x^3 + b over primes p = 1 (mod 3) with r < 1000
     (direct point counting), confirming mu in <-lam> occurs ONLY at r = 7!
"""

import json
import time


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1 if d == 2 else 2
    return True


def count_j0_curve(p: int, b: int) -> int:
    # Exact Legendre count of y^2 = x^3 + b over F_p
    cnt = 1  # point at infinity
    half = (p - 1) // 2
    for x in range(p):
        rhs = (x * x * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, half, p) == 1:
            cnt += 2
    return cnt


def main():
    t0 = time.perf_counter()
    primes_checked = 0
    roots_checked = 0
    exc_in_sextic = []
    exc_mu_zero = []
    exc_mu6_neg1 = []

    for r in range(2, 1000):
        if not is_prime(r):
            continue
        primes_checked += 1
        for lam in range(r):
            if (lam * lam + lam + 1) % r != 0:
                continue
            roots_checked += 1
            mu = (1 + 2 * lam) % r
            assert (mu * mu) % r == (-3) % r
            assert pow(mu, 6, r) == (-27) % r
            sextic = {1 % r, (-1) % r, lam, (-lam) % r, (lam * lam) % r, (-(lam * lam)) % r}
            in_s = mu in sextic
            assert in_s == (r == 7), f"Unexpected in_sextic at r={r}, lam={lam}"
            if in_s and r not in exc_in_sextic:
                exc_in_sextic.append(r)
            assert (mu == 0) == (r == 3)
            if mu == 0 and r not in exc_mu_zero:
                exc_mu_zero.append(r)
            assert (pow(mu, 6, r) == (-1) % r) == (r == 13)
            if pow(mu, 6, r) == (-1) % r and r not in exc_mu6_neg1:
                exc_mu6_neg1.append(r)

    # Census of all prime-order j=0 curves over p = 1 (mod 3), p <= 1030, with r < 1000
    curves_checked = 0
    curve_exc_r = set()
    for p in range(7, 1030):
        if not (is_prime(p) and p % 3 == 1):
            continue
        # Test one representative from each of the 6 sextic twist classes
        # Find primitive root g mod p
        g = 2
        while True:
            ok = True
            for q in (2, 3):
                if pow(g, (p - 1) // q, p) == 1:
                    ok = False
                    break
            if ok:
                break
            g += 1
        for e in range(6):
            b = pow(g, e, p)
            r = count_j0_curve(p, b)
            if r < 1000 and is_prime(r):
                curves_checked += 1
                roots = [lam for lam in range(r) if (lam * lam + lam + 1) % r == 0]
                assert len(roots) >= 1
                for lam in roots:
                    mu = (1 + 2 * lam) % r
                    sextic = {1 % r, (-1) % r, lam, (-lam) % r, (lam * lam) % r, (-(lam * lam)) % r}
                    if mu in sextic:
                        curve_exc_r.add(r)

    assert exc_in_sextic == [7]
    assert exc_mu_zero == [3]
    assert exc_mu6_neg1 == [13]
    assert sorted(curve_exc_r) == [7]

    elapsed = time.perf_counter() - t0
    out = {
        "ok": True,
        "primes_lt_1000_checked": primes_checked,
        "roots_checked": roots_checked,
        "exceptional_primes_mu_in_sextic": exc_in_sextic,
        "exceptional_primes_mu_eq_zero": exc_mu_zero,
        "exceptional_primes_mu6_eq_neg1": exc_mu6_neg1,
        "j0_prime_order_curves_r_lt_1000_checked": curves_checked,
        "j0_curve_exceptional_r": sorted(curve_exc_r),
        "elapsed_s": round(elapsed, 3),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact census of the finite-field cubic splitting law.

Family A: seeded random monic cubics X^3 + a X^2 + b X + c over odd primes p.
Family B: psi-fiber cubics X^3 + 3 x_R X^2 + 4 b on j = 0 curves y^2 = x^3 + b
          with prime group order, sampled at subgroup points with y_R != 0.

For every cubic we compute the discriminant from the coefficient formula, its
Legendre symbol, the exact number of roots in F_p, and test:
  (i)   D == 0            <=>  repeated root (gcd with derivative is nonconstant)
  (ii)  D non-square      =>   exactly one F_p root  (type (1,2))
  (iii) D nonzero square  =>   0 or 3 F_p roots      (type (3) or (1,1,1))
  (iv)  psi-fiber only:   D == -432 b (x_R^3 + b) and (D == 0 <=> y_R == 0)

Deterministic: stdlib only, fixed seed, no networking.
"""
import json
import random
import sys

SEED = 20261213
P_A = [p for p in (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)]
N_A_PER_P = 120          # 21 primes * 120 = 2520 random cubics
P_B = [p for p in (7, 13, 19, 31, 37, 43, 61, 67, 73, 79, 97, 103, 109, 127, 139, 151, 157, 163, 181, 193)]


def disc_cubic(a, b, c, p):
    """Discriminant of X^3 + a X^2 + b X + c (monic)."""
    return (a * a * b * b - 4 * b * b * b - 4 * a * a * a * c
            - 27 * c * c + 18 * a * b * c) % p


def roots_count(a, b, c, p):
    """Number of roots of X^3 + a X^2 + b X + c in F_p by exhaustive evaluation."""
    return sum(1 for x in range(p) if (x * x * x + a * x * x + b * x + c) % p == 0)


def legendre(x, p):
    x %= p
    if x == 0:
        return 0
    return 1 if pow(x, (p - 1) // 2, p) == 1 else -1


def is_square(x, p):
    return legendre(x, p) == 1


def curve_points(b, p):
    pts = [(0, 0)]  # placeholder for O, replaced below
    pts = []
    for x in range(p):
        rhs = (x * x * x + b) % p
        if rhs == 0:
            pts.append((x, 0))
            continue
        # sqrt via Tonelli-Shanks (p arbitrary odd)
        if pow(rhs, (p - 1) // 2, p) != 1:
            continue
        y = tonelli(rhs, p)
        pts.append((x, y))
        if y != 0:
            pts.append((x, p - y))
    return pts


def tonelli(n, p):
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
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m, c = i, bb * bb % p
        t, r = t * c % p, r * bb % p
    return r


def is_prime(n):
    if n < 2:
        return False
    for q in range(2, int(n ** 0.5) + 1):
        if n % q == 0:
            return False
    return True


def main():
    rng = random.Random(SEED)
    stats = {
        "family_A": {"samples": 0, "D0": 0, "square": 0, "nonsquare": 0,
                     "type_0": 0, "type_1": 0, "type_3": 0},
        "family_B": {"samples": 0, "D0": 0, "square": 0, "nonsquare": 0,
                     "type_0": 0, "type_1": 0, "type_3": 0, "curves": 0},
        "violations": {"i_repeated_iff_D0": 0, "ii_nonsquare_one_root": 0,
                       "iii_square_zero_or_three": 0, "iv_collapse": 0,
                       "iv_zero_iff_y0": 0, "v_square_b_implies_3_divides_order": 0,
                       "v_prime_order_implies_b_nonsquare": 0},
        "family_C": {"pairs": 0, "square_b": 0, "square_b_with_odd_order": 0},
    }

    # ---- Family A: random monic cubics ----
    for p in P_A:
        for _ in range(N_A_PER_P):
            a = rng.randrange(p)
            b = rng.randrange(p)
            c = rng.randrange(p)
            D = disc_cubic(a, b, c, p)
            nr = roots_count(a, b, c, p)
            # repeated root via gcd with derivative: 3x^2+2ax+b shares a root with f
            repeated = any(((3 * x * x + 2 * a * x + b) % p == 0
                            and (x * x * x + a * x * x + b * x + c) % p == 0) for x in range(p))
            stats["family_A"]["samples"] += 1
            if (D == 0) != repeated:
                stats["violations"]["i_repeated_iff_D0"] += 1
            if D == 0:
                stats["family_A"]["D0"] += 1
            elif is_square(D, p):
                stats["family_A"]["square"] += 1
                if nr not in (0, 3):
                    stats["violations"]["iii_square_zero_or_three"] += 1
                stats["family_A"][f"type_{nr}"] = stats["family_A"].get(f"type_{nr}", 0) + 1
            else:
                stats["family_A"]["nonsquare"] += 1
                if nr != 1:
                    stats["violations"]["ii_nonsquare_one_root"] += 1
                stats["family_A"][f"type_{nr}"] = stats["family_A"].get(f"type_{nr}", 0) + 1

    # ---- Family B: psi-fiber cubics on j = 0 curves with prime order ----
    for p in P_B:
        if p % 3 != 1:
            continue
        for b in range(1, p):
            N = 1 + len(curve_points(b, p))
            if not is_prime(N) or N <= 3:
                continue
            stats["family_B"]["curves"] += 1
            if legendre(b, p) == 1:
                stats["family_B"]["curves_b_square"] = stats["family_B"].get("curves_b_square", 0) + 1
            else:
                stats["family_B"]["curves_b_nonsquare"] = stats["family_B"].get("curves_b_nonsquare", 0) + 1
            for (xr, yr) in curve_points(b, p):
                if yr == 0:
                    continue
                D = disc_cubic(3 * xr % p, 0, 4 * b % p, p)
                nr = roots_count(3 * xr % p, 0, 4 * b % p, p)
                # collapse identity Delta = -432 b (xr^3+b)
                if D != (-432 * b * (xr * xr * xr + b)) % p:
                    stats["violations"]["iv_collapse"] += 1
                if (D == 0) != (yr == 0):
                    stats["violations"]["iv_zero_iff_y0"] += 1
                stats["family_B"]["samples"] += 1
                if D == 0:
                    stats["family_B"]["D0"] += 1
                elif is_square(D, p):
                    stats["family_B"]["square"] += 1
                    if nr not in (0, 3):
                        stats["violations"]["iii_square_zero_or_three"] += 1
                else:
                    stats["family_B"]["nonsquare"] += 1
                    if nr != 1:
                        stats["violations"]["ii_nonsquare_one_root"] += 1
                    stats["family_B"][f"type_{nr}"] = stats["family_B"].get(f"type_{nr}", 0) + 1

    # ---- Family C: structural test, square b forces 3 | #E ----
    for p in P_B:
        if p % 3 != 1:
            continue
        for b in range(1, p):
            N = 1 + len(curve_points(b, p))
            stats["family_C"]["pairs"] += 1
            if legendre(b, p) == 1:
                stats["family_C"]["square_b"] += 1
                if N % 3 != 0:
                    stats["violations"]["v_square_b_implies_3_divides_order"] += 1
                if N % 2 == 1:
                    stats["family_C"]["square_b_with_odd_order"] += 1
            if is_prime(N) and N > 3 and legendre(b, p) == 1:
                stats["violations"]["v_prime_order_implies_b_nonsquare"] += 1

    total_violations = sum(stats["violations"].values())
    out = {
        "ok": total_violations == 0,
        "seed": SEED,
        "n_primes_A": len(P_A),
        "n_primes_B": len(P_B),
        "family_A_samples": stats["family_A"]["samples"],
        "family_B_samples": stats["family_B"]["samples"],
        "family_B_curves": stats["family_B"]["curves"],
        "violations": stats["violations"],
        "family_A_breakdown": stats["family_A"],
        "family_B_breakdown": stats["family_B"],
        "family_C_breakdown": stats["family_C"],
    }
    print(json.dumps(out, sort_keys=True))
    return 0 if total_violations == 0 else 1


if __name__ == "__main__":
    sys.exit(main())

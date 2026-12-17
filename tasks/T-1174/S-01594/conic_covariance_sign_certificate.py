"""Verify finite-field covariance signs by exact polynomial interpolation."""

import argparse
from fractions import Fraction
from math import comb, gcd, lcm
import json

from conic_deletion_covariance import different_pair_total, exact_moments
from conic_general_center_moments import involution_fixed_points
from t1000_centers import prime_power


def residue_pattern(q, p, r):
    """Data determining the polynomial formula at a residue class."""
    return p, tuple(
        (fixed, d, p != 2 and torus // 2 % d == 0)
        for fixed, torus in ((2, q - 1), (0, q + 1))
        for d in range(2, 2 * r + 1) if torus % d == 0
    )


def regimes(r, binary):
    modulus = lcm(*(2 * d for d in range(1, 2 * r + 1)))
    samples = {}
    if not binary:
        generic = 2 * r + 1
        for a in range(1, modulus):
            if gcd(a, modulus) == 1:
                samples.setdefault(residue_pattern(a, generic, r), a)
    primes = (2,) if binary else tuple(p for p in range(3, 2 * r + 1) if prime_power(p) == (p, 1))
    for p in primes:
        q = p
        while q < 2 * r:
            q *= p
        seen = set()
        while q % modulus not in seen:
            residue = q % modulus
            seen.add(residue)
            samples.setdefault(residue_pattern(q, p, r), residue)
            q *= p
    return modulus, samples


def covariance_numerator(q, p, r):
    first = sum(weight * comb((q + 1 - fixed) // 2, r)
                for fixed, weight in involution_fixed_points(q, p).items())
    joint = different_pair_total(q, p, r)
    return joint * comb(q + 1, 2 * r) - 2 * r * (q + 1 - 2 * r) * first**2


def shifted_coefficients(r, p, representative, modulus, threshold):
    """Return exact coefficients in q-threshold, using a fixed progression."""
    degree = 2 * r + max(5, 4 + (r - 1) // 2)
    start = representative + max(0, (2 * r - representative + modulus - 1) // modulus) * modulus
    differences = [covariance_numerator(start + j * modulus, p, r)
                   for j in range(degree + 2)]
    coefficients = [Fraction(0)] * (degree + 1)
    basis = [Fraction(1)]
    for k in range(degree + 1):
        for index, value in enumerate(basis):
            coefficients[index] += differences[0] * value
        differences = [b - a for a, b in zip(differences, differences[1:])]
        shift = start + k * modulus - threshold
        next_basis = [Fraction(0)] * (len(basis) + 1)
        for index, value in enumerate(basis):
            scaled = value / ((k + 1) * modulus)
            next_basis[index] -= shift * scaled
            next_basis[index + 1] += scaled
        basis = next_basis
    assert differences == [0]
    return coefficients


def uniform_sign(r, binary, direction, threshold):
    modulus, patterns = regimes(r, binary)
    failures = []
    for (p, pattern), representative in patterns.items():
        coeff = shifted_coefficients(r, p, representative, modulus, threshold)
        if coeff[0] * direction <= 0 or any(v * direction < 0 for v in coeff):
            failures.append((p, representative, pattern))
    return len(patterns), failures


def expected_sign(q, r):
    if r == 4:
        return 0 if q in (8, 9) else -1
    if r == 5:
        if q == 11:
            return 0
        return -1 if q in (13, 17, 19) else 1
    if q == 13:
        return 0
    return 1 if q % 2 and (q == 49 or q >= 61) else -1


def verify_sign_table():
    threshold = 128
    regime_counts = {}
    checked = 0
    for r, direction_odd, direction_even in ((4, -1, -1), (5, 1, 1), (6, 1, -1)):
        for binary, direction in ((False, direction_odd), (True, direction_even)):
            count, failures = uniform_sign(r, binary, direction, threshold)
            assert not failures
            regime_counts[f"{r}:{'even' if binary else 'odd'}"] = count
        for q in range(2 * r, threshold):
            if not prime_power(q):
                continue
            covariance = exact_moments(q, r)[2]
            assert (covariance > 0) - (covariance < 0) == expected_sign(q, r), (q, r)
            checked += 1
    return {"ok": True, "threshold": threshold, "regime_counts": regime_counts,
            "small_field_checks": checked}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threshold", type=int)
    args = parser.parse_args()
    if args.threshold is None:
        print(json.dumps(verify_sign_table(), sort_keys=True))
        return
    checked = {}
    for r, direction_odd, direction_even in ((4, -1, -1), (5, 1, 1), (6, 1, -1)):
        for binary, direction in ((False, direction_odd), (True, direction_even)):
            num, failures = uniform_sign(r, binary, direction, args.threshold)
            checked[f"{r}:{'even' if binary else 'odd'}"] = [num, len(failures)]
    print(json.dumps({"threshold": args.threshold, "regimes_and_failures": checked}, sort_keys=True))


if __name__ == "__main__":
    main()

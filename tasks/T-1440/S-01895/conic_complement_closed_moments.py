"""Closed first and second counts for binary odd supports via their complements."""

import argparse
import json
from fractions import Fraction
from math import comb, factorial

from conic_deletion_covariance import small_totients


def semisimple_support_count(q, a, d, split):
    """Fixed pair with semisimple product of odd order d and a 2a-complement."""
    cycles, remainder = divmod(q + 1 - 2 * split - d, 2 * d)
    assert not remainder and cycles >= 0
    result = 0
    for shared in range(1 + split):
        quota = a - shared
        if quota < 0:
            continue
        complete, spare = divmod(quota, d)
        if spare == 0:
            result += comb(cycles, complete)
        elif 2 * spare <= d - 1:
            # One selected extremity, either one, or two separated end runs.
            result += (2 * spare + 1) * comb(cycles, complete)
        after_path = quota - (d + 1) // 2
        if after_path >= 0 and cycles:
            complete = after_path // d
            result += 2 * d * cycles * comb(cycles - 1, complete)
    if split:
        # With the entire odd path, the second run can be an endpoint of
        # the shared edge by itself, leaving both its colors unmatched.
        after_path = a - (d + 1) // 2
        if after_path >= 0 and after_path % d == 0:
            result += 2 * comb(cycles, after_path // d)
    return result


def unipotent_support_count(q, a):
    """Fixed pair with common fixed label and alternating squares."""
    cycles = q // 4
    complete, remainder = divmod(a, 2)
    without_fixed = comb(cycles, complete) if not remainder else 0
    # With the fixed label, one partly selected square contributes either
    # one vertex (odd a) or three vertices (even a).
    complete = (a - 1) // 2
    with_fixed = 4 * cycles * comb(cycles - 1, complete)
    return without_fixed + with_fixed


def closed_complement_moments(q, missing):
    """Unnormalized (support count, first incidence, ordered distinct pairs)."""
    if q <= 1 or q & (q - 1) or missing < 0 or missing % 2 or missing >= q:
        raise ValueError("use a binary field and a nonnegative even complement smaller than q")
    a = missing // 2
    total = comb(q + 1, missing)
    first = (missing + 1) * (q * q - 1) * comb(q // 2, a)
    if not a:
        return total, first, first * (first - 1)
    group = q * (q * q - 1)
    second = (q * q - 1) * (q - 2) * unipotent_support_count(q, a)
    phi = small_totients(2 * a)
    for split, torus in ((True, q - 1), (False, q + 1)):
        totients_left = torus - 1
        for d in range(3, 2 * a + 1, 2):
            if torus % d:
                continue
            totients_left -= phi[d]
            second += group * phi[d] // 2 * semisimple_support_count(q, a, d, split)
        # With d>2a the only paths are short runs ending at selected fixed
        # labels. The split case permits a second choice taking the shared edge.
        windows = (2 * a + 1) + split * (2 * a - 1)
        second += group * totients_left // 2 * windows
    return total, first, second


def leading_ordered(a):
    """(power of q, coefficient) at fixed complement size 2a."""
    if a < 0:
        raise ValueError("the complement size cannot be negative")
    if a < 3:
        return ((4, 1), (2, 9), (0, 210))[a]
    k = a // 2
    coefficient = Fraction(factorial(2 * a), 4**k * factorial(k))
    if not a % 2:
        coefficient *= 2 * a + 1
    return 3 - 2 * a + (a + 1) // 2, coefficient


def verify():
    from conic_binary_near_full import complement_moments, near_full_distribution

    fields = (2, 4, 8, 16, 32, 64, 128)
    checks = 0
    for q in fields:
        for missing in range(0, min(q, 19), 2):
            assert closed_complement_moments(q, missing) == complement_moments(q, missing), (q, missing)
            if missing <= 8:
                raw = near_full_distribution(q, missing)
                assert closed_complement_moments(q, missing) == (
                    sum(raw.values()), sum(k * v for k, v in raw.items()),
                    sum(k * (k - 1) * v for k, v in raw.items()),
                )
            checks += 1
    for a in range(3, 19):
        q = 2**16
        total, _, second = closed_complement_moments(q, 2 * a)
        exponent, coefficient = leading_ordered(a)
        ratio = Fraction(second, total) / (coefficient * Fraction(q) ** exponent)
        assert abs(ratio - 1) <= Fraction(1, 50)
    assert leading_ordered(3) == (-1, 180)
    assert leading_ordered(4) == (-3, 11340)
    return {"ok": True, "exact_comparisons": checks, "lead_missing_six": 180,
            "lead_missing_eight": 11340}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=int)
    parser.add_argument("--missing", type=int, default=8)
    args = parser.parse_args()
    if args.field is None:
        print(json.dumps(verify(), sort_keys=True))
    else:
        total, first, second = closed_complement_moments(args.field, args.missing)
        print(json.dumps({"ok": True, "field": args.field, "missing": args.missing,
                          "supports": total, "first": first, "ordered_second": second}))


if __name__ == "__main__":
    main()

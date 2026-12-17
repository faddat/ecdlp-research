"""Finite-field orbit counts for seven conic labels with every deletion positive."""

from collections import Counter
from fractions import Fraction
from math import gcd
import json

from t1000_centers import prime_power


SPECIAL_ODD = {
    # (center count, minimal field degree, stabilizer order, number of classes).
    3: ((18, 2, 6, 1),),
    7: ((9, 2, 3, 1), (28, 1, 42, 1)),
    13: ((9, 1, 2, 1), (9, 2, 3, 1), (10, 1, 6, 1), (10, 2, 2, 1),
         (12, 1, 2, 1), (12, 1, 3, 1)),
}


def cubic_quartic_count(p, degree):
    q = p ** degree
    if q % 3 != 1:
        return 0
    if p % 3 == 2:
        # The conjugate primitive third roots first occur over F_(p^2).
        # The norm of 3 minus either root is 13.
        return 2 * int(degree % 4 == 0 or pow(13, (p - 1) // 2, p) == 1)
    if degree % 2 == 0:
        return 2
    root = next(value for a in range(2, p)
                if (value := pow(a, (p - 1) // 3, p)) != 1)
    return sum(pow((3 - root_value) % p, (p - 1) // 2, p) == 1
               for root_value in (root, root * root % p))


def orbit_counts(q):
    p, degree = prime_power(q)
    counts = Counter()
    if p == 2:
        R = q - 2 ** gcd(2, degree)
        i3, i4 = int(degree % 3 == 0), int(degree % 4 == 0)
        binary_exact = Fraction((q - 2) * (q - 4), 168) - Fraction(R, 6) + i4 + Fraction(6 * i3, 7)
        binary_nine = Fraction(R, 6) - 2 * i4 - i3
        assert binary_exact.denominator == binary_nine.denominator == 1
        counts[7, 1] = int(binary_exact)
        counts[7, 2] = 4 * i4
        counts[9, 1] = int(binary_nine)
        counts[9, 3] = 2 * i4
        counts[11, 1] = i4
        counts[21, 14] = i3
    else:
        if q % 7 in (1, 6):
            counts[7, 14] = 1
            if p != 13:
                counts[7, 1] = counts[7, 2] = 1
        if p == 17:
            counts[7, 2] += 1
        if p in SPECIAL_ODD:
            for centers, least_degree, stabilizer, amount in SPECIAL_ODD[p]:
                if degree % least_degree == 0:
                    counts[centers, stabilizer] += amount
        else:
            counts[10, 2] = int(pow(2, (q - 1) // 2, p) == 1)
            counts[9, 3] = int(q % 3 == 1) + cubic_quartic_count(p, degree)
    assert all(value >= 0 for value in counts.values())
    return {key: value for key, value in sorted(counts.items()) if value}


def raw_counts(q):
    results = Counter()
    group = q * (q * q - 1)
    for (centers, stabilizer), multiplicity in orbit_counts(q).items():
        assert group % stabilizer == 0
        results[centers] += multiplicity * (group // stabilizer)
    return dict(sorted(results.items()))


if __name__ == "__main__":
    import sys
    for field_order in map(int, sys.argv[1:]):
        print(json.dumps({"q": field_order, "raw": raw_counts(field_order)}))

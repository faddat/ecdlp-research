"""Counts for exactly seven centers and at least one negative deletion."""

from collections import Counter
import json

from shared_edge_modular import Poly, Prime
from t1000_centers import prime_power


P133 = (1, 3, 3)
P223 = (2, 2, 3)
P1123 = (1, 1, 2, 3)
P1222 = (1, 2, 2, 2)
P11113 = (1, 1, 1, 1, 3)
P11122 = (1, 1, 1, 2, 2)

# (profile, minimal degree over the prime field, stabilizer order, classes)
EXCEPTIONS = {
    2: ((P11113, 4, 2, 2),),
    3: ((P11113, 3, 1, 3), (P133, 4, 1, 1), (P1222, 3, 1, 1)),
    5: ((P11113, 3, 1, 3), (P11113, 3, 2, 3)),
    7: ((P11113, 2, 1, 2), (P11113, 3, 2, 3), (P1123, 2, 1, 1), (P133, 4, 1, 1)),
    11: ((P11113, 2, 2, 2),),
    13: ((P11113, 2, 1, 2), (P11113, 2, 2, 2), (P1123, 2, 1, 1), (P133, 4, 1, 1)),
    17: ((P11113, 2, 1, 2), (P11113, 2, 2, 2), (P1123, 2, 1, 1), (P133, 4, 1, 1),
         (P11122, 1, 2, 1)),
    19: ((P11113, 2, 1, 2), (P11113, 3, 2, 3), (P133, 2, 1, 1), (P223, 1, 2, 1),
         (P11122, 1, 2, 1)),
    23: ((P11113, 1, 2, 1), (P11113, 2, 2, 2), (P11113, 3, 1, 3),
         (P1123, 1, 1, 1), (P1123, 2, 1, 1), (P133, 4, 1, 1), (P223, 1, 2, 1)),
    31: ((P11113, 1, 2, 2), (P11113, 3, 1, 3), (P1123, 1, 1, 1), (P133, 1, 1, 1)),
}


def root_count(p, q, coefficients):
    ring = Poly(Prime(p))
    polynomial = ring.trim(coefficient % p for coefficient in coefficients)
    variable = (0, 1)
    fixed = ring.add(ring.powmod(variable, q, polynomial), ring.neg(variable))
    return len(ring.gcd(polynomial, fixed)) - 1


def counts(q):
    p, degree = prime_power(q)
    totals = Counter()
    if p in EXCEPTIONS:
        for profile, minimum_degree, stabilizer, multiplicity in EXCEPTIONS[p]:
            if degree % minimum_degree == 0:
                totals[profile, stabilizer] += multiplicity
    else:
        totals[P1123, 1] = int(pow(5, (q - 1) // 2, p) == 1)
        totals[P133, 1] = int(q % 5 == 1)
        totals[P11113, 2] = root_count(p, q, (-3, 4, -3, 1))
        totals[P11113, 1] = root_count(p, q, (-2, 2, -2, 1))
    return {key: value for key, value in sorted(totals.items()) if value}


if __name__ == "__main__":
    import sys
    for q in map(int, sys.argv[1:]):
        print(json.dumps({"q": q, "orbits": [(*key, value) for key, value in counts(q).items()]}))

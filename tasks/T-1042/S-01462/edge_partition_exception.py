"""Eliminate the remaining perfect factorization by integer polynomials."""

import json
from itertools import combinations
from collections import Counter

from odd_involution_symbolic import (
    add, sub, mul, prod, primitive, saturate, resultant, prime_divisors,
    poly_gcd, divide, neg, rep_mod, matchings,
)


def determinant(rows):
    a, b, c = rows
    return sub(
        add(add(prod((a[0], b[1], c[2])), prod((a[1], b[2], c[0]))),
            prod((a[2], b[0], c[1]))),
        add(add(prod((a[0], b[2], c[1])), prod((a[1], b[0], c[2]))),
            prod((a[2], b[1], c[0]))),
    )


def mark(rows):
    return [tuple(tuple(map(int, pair)) for pair in row.split("|")) for row in rows]


def solve():
    # t is label 6, D=1-2t+2t². These coordinates have finite denominator D.
    D, a, b, c, d = (1, -2, 2), (0, 1, -1, 1), (0, 0, 1, -1, 1), (0, 0, 0, 1), (0, 1, -2, 2)
    points = (None, (), D, a, b, c, d)

    def line(left, right):
        x, y = points[left], points[right]
        if x is None:
            return (neg(y), D, ())
        return (mul(x, y), neg(mul(add(x, y), D)), mul(D, D))

    def value(matching):
        return determinant(tuple(line(*pair) for pair in matching))

    system = mark((
        "12|34|56", "03|25|46", "04|16|35", "05|14|26",
        "06|15|23", "01|24|36", "02|13|45",
    ))
    forbidden = mul(D, prod(sub(x, y) for x, y in combinations(points[1:], 2)))
    raw = [value(matching) for matching in system]
    violated = [primitive(saturate(polynomial, forbidden)) for polynomial in raw if polynomial]
    candidates = set.union(*(prime_divisors(content) for _, content in violated))
    for (f, _), (g, _) in combinations(violated, 2):
        if poly_gcd(f, g) == (1,):
            candidates |= prime_divisors(resultant(f, g))
            break
    else:
        raise AssertionError("Need a coprime pair in characteristic zero")
    potential = {}
    for p in sorted(candidates):
        common = ()
        for polynomial in raw:
            common = poly_gcd(common, polynomial, p)
        common = saturate(common, forbidden, p)
        if len(common) == 1:
            continue
        assert len(common) == 2  # the only field-valued root is rational
        matching_counts = []
        extra_for_infinity = []
        for omitted in range(7):
            present = tuple(i for i in range(7) if i != omitted)
            zeros = [matching for matching in matchings(present)
                     if not divide(rep_mod(value(matching), p), common, p)[1]]
            matching_counts.append(len(zeros))
            if omitted == 0:
                extra_for_infinity = [matching for matching in zeros if matching != system[0]]
        potential[p] = (common, matching_counts, extra_for_infinity)
    assert candidates == {13}
    assert potential[13][:2] == ((11, 1), [4, 1, 1, 1, 1, 1, 1])
    return violated, sorted(candidates), potential


if __name__ == "__main__":
    remaining, primes, potential = solve()
    print(json.dumps({
        "saturated_equations_primitive_and_content": [(f, str(c)) for f, c in remaining],
        "candidate_positive_characteristics": primes,
        "root_polynomial_and_counts": potential,
    }, indent=2))

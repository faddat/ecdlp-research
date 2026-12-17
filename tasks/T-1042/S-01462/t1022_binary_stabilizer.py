"""Exact polynomial and finite-field checks for translation-stable supports."""

from collections import Counter
from itertools import combinations
import json


def binary_product(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        b >>= 1
    return result


def binary_division(a, b):
    quotient = 0
    while a.bit_length() >= b.bit_length():
        shift = a.bit_length() - b.bit_length()
        quotient ^= 1 << shift
        a ^= b << shift
    return quotient, a


def irreducible_factors(polynomial):
    assert polynomial
    factors = set()
    degree = 1
    while 2 * degree <= polynomial.bit_length() - 1:
        for candidate in range(1 << degree, 2 << degree):
            quotient, remainder = binary_division(polynomial, candidate)
            while remainder == 0:
                factors.add(candidate)
                polynomial = quotient
                quotient, remainder = binary_division(polynomial, candidate)
        degree += 1
    if polynomial != 1:
        factors.add(polynomial)
    return factors


def pairings(items):
    if not items:
        yield ()
        return
    first, *rest = items
    for index, partner in enumerate(rest):
        for remaining in pairings(rest[:index] + rest[index + 1 :]):
            yield ((first, partner), *remaining)


def cross(a, b, mul):
    return (
        mul(a[1], b[2]) ^ mul(a[2], b[1]),
        mul(a[2], b[0]) ^ mul(a[0], b[2]),
        mul(a[0], b[1]) ^ mul(a[1], b[0]),
    )


def dot(a, b, mul):
    return mul(a[0], b[0]) ^ mul(a[1], b[1]) ^ mul(a[2], b[2])


def forms_for_deletion(points):
    def chord(a, b):
        if a is None:
            return (b, 1, 0)
        if b is None:
            return (a, 1, 0)
        return (binary_product(a, b), a ^ b, 1)

    determinant = []
    for matching in pairings(range(6)):
        a, b, c = (chord(points[i], points[j]) for i, j in matching)
        determinant.append(dot(cross(a, b, binary_product), c, binary_product))
    assert len(determinant) == 15
    return determinant


def symbolic_classification():
    result = []
    # Bitmasks for polynomial coefficients in F_2[t]. In the second case the
    # finite coordinates have all been multiplied by t+1.
    for step, a, b in ((0b1, 0b111, 0b101), (0b11, 0b1, 0b111)):
        support = (0, step, a, a ^ step, b, b ^ step, None)
        groups = [forms_for_deletion(support[:i] + support[i + 1 :]) for i in (0, 2, 4, 6)]
        generic = [forms.count(0) for forms in groups]
        assert 0 in generic
        factors = {value: irreducible_factors(value) for forms in groups for value in forms if value}
        admissible = set.union(*factors.values()) - {0b10, 0b11, 0b111}
        positive = {}
        for factor in sorted(admissible):
            counts = [sum(value == 0 or factor in factors[value] for value in forms) for forms in groups]
            if all(counts):
                positive[factor] = counts
        result.append(positive)
    assert result == [
        {11: [3] * 4, 13: [3] * 4, 25: [1] * 4, 31: [1] * 4},
        {11: [3] * 4, 13: [3] * 4, 19: [1] * 4, 31: [1] * 4},
    ]
    return result


def finite_stabilized_supports():
    q, modulus = 16, 0b11001
    assert irreducible_factors(modulus) == {modulus}

    def mul(a, b):
        return binary_division(binary_product(a, b), modulus)[1]

    inverses = {a: next(b for b in range(1, q) if mul(a, b) == 1) for a in range(1, q)}
    conic = [(1, a, mul(a, a)) for a in range(q)] + [(0, 0, 1)]
    lines = {pair: cross(*(conic[i] for i in pair), mul) for pair in combinations(range(q + 1), 2)}

    def concurrence(points):
        centers = []
        for matching in pairings(range(6)):
            a, b, c = (lines[points[i], points[j]] for i, j in matching)
            intersection = cross(a, b, mul)
            if dot(intersection, c, mul) == 0:
                scale = inverses[next(x for x in intersection if x)]
                centers.append(tuple(mul(scale, x) for x in intersection))
        return centers

    hits = {}
    for choices in combinations(range(0, q, 2), 3):
        support = tuple(sorted(x for a in choices for x in (a, a ^ 1))) + (q,)
        centers = [concurrence(support[:i] + support[i + 1 :]) for i in range(7)]
        if all(len(group) == 1 for group in centers):
            center = tuple(group[0] for group in centers)
            assert len(set(center)) == 7
            assert all(mul(x, z) ^ mul(y, y) for x, y, z in center)
            hits[support] = center

    census = len(hits)
    representatives = {}
    for representative in sorted(hits):
        # A translation changes only finite parameters and preserves their pair structure.
        orbit = {
            tuple(sorted(t ^ shift for t in representative[:-1])) + (q,)
            for shift in range(q)
        }
        if representative != min(orbit):
            continue
        assert len(orbit) == 8 and orbit <= hits.keys()
        centers = hits[representative]
        determinant = dot(cross(centers[0], centers[1], mul), centers[2], mul)
        assert determinant
        representatives[representative] = determinant
    assert len(representatives) == 4 and census == 32
    assert Counter(representatives.values()) == Counter([2, 11, 4, 3])
    return census, list(representatives.items())


if __name__ == '__main__':
    factors = symbolic_classification()
    count, representatives = finite_stabilized_supports()
    print(json.dumps({
        "ok": True,
        "positive_factor_masks": factors,
        "field_16_supports_fixed_by_translation": count,
        "representatives_and_center_determinants": representatives,
    }))

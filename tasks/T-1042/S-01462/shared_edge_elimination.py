"""Explore all concurrent matching systems using the shared-edge chart."""

import json
from itertools import permutations
from functools import cache

from odd_involution_symbolic import (
    add as add_a, sub as sub_a, mul as mul_a, neg as neg_a, primitive,
    saturate, matchings, divide, poly_gcd, resultant, prime_divisors,
)


def trim_b(coefficients):
    coefficients = list(coefficients)
    while coefficients and not coefficients[-1]:
        coefficients.pop()
    return tuple(coefficients)


def add_b(left, right):
    return trim_b(
        add_a(left[i] if i < len(left) else (), right[i] if i < len(right) else ())
        for i in range(max(len(left), len(right)))
    )


def neg_b(polynomial):
    return tuple(neg_a(coefficient) for coefficient in polynomial)


def sub_b(left, right):
    return add_b(left, neg_b(right))


def mul_b(left, right):
    if not left or not right:
        return ()
    result = [()] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] = add_a(result[i + j], mul_a(a, b))
    return trim_b(result)


def product(values, multiply, unit):
    result = unit
    for value in values:
        result = multiply(result, value)
    return result


def determinant(matrix, multiply, add, sub, unit):
    size = len(matrix)
    result = ()
    for order in permutations(range(size)):
        inversions = sum(order[i] > order[j] for i in range(size) for j in range(i + 1, size))
        value = product((matrix[i][order[i]] for i in range(size)), multiply, unit)
        result = (sub if inversions % 2 else add)(result, value)
    return result


def resultant_b(left, right):
    if not left or not right:
        return ()
    if len(left) == len(right) == 1:
        return left[0]
    left, right = tuple(reversed(left)), tuple(reversed(right))
    m, n = len(left) - 1, len(right) - 1
    matrix = [((),) * i + left + ((),) * (n - 1 - i) for i in range(n)]
    matrix += [((),) * i + right + ((),) * (m - 1 - i) for i in range(m)]
    return determinant(matrix, mul_a, add_a, sub_a, (1,))


def remove_forbidden_b(polynomial):
    a = (0, 1)
    a2 = (0, 0, 1)
    factors = (((), (1,)), ((-1,), (1,)), ((0, -1), (1,)),
               ((-1,), a), ((-1,), a2))
    for constant, leading in factors:
        while len(polynomial) > 1:
            remainder = list(polynomial)
            quotient = [()] * (len(remainder) - 1)
            for i in range(len(quotient) - 1, -1, -1):
                coefficient, leftover = divide(remainder[i + 1], leading)
                if leftover:
                    break
                assert all(x.denominator == 1 for x in coefficient)
                quotient[i] = tuple(int(x) for x in coefficient)
                remainder[i] = sub_a(remainder[i], mul_a(coefficient, constant))
            else:
                if not remainder[0]:
                    polynomial = trim_b(quotient)
                    continue
            break
    return polynomial


def equations():
    # Homogeneous parameters for infinity, zero, a, b, 1, ab, a^{-1}.
    one = ((1,),)
    a = ((0, 1),)
    ab = ((), (0, 1))
    a2b = ((), (0, 0, 1))
    points = ((one, ()), ((), one), (a, one), (ab, a), (one, one), (a2b, a), (one, a))

    def chord(i, j):
        u, v = points[i]
        x, y = points[j]
        return mul_b(u, x), neg_b(add_b(mul_b(u, y), mul_b(v, x))), mul_b(v, y)

    def value(pairs):
        rows = [chord(i, j) for i, j in pairs]
        return determinant(rows, mul_b, add_b, sub_b, one)

    return {
        omitted: [(pairs, value(pairs)) for pairs in matchings(tuple(i for i in range(7) if i != omitted))]
        for omitted in range(7)
    }


def analyze():
    forms = equations()
    forms = {omitted: [(pairs, remove_forbidden_b(polynomial)) for pairs, polynomial in group]
             for omitted, group in forms.items()}
    forbidden_a = (0, -1, 0, 1)
    first_zero = []
    factors = {}
    for i, (_, left) in enumerate(forms[0]):
        for j, (_, right) in enumerate(forms[1]):
            pair = (i, j)
            resultant = resultant_b(left, right)
            if not resultant:
                first_zero.append(pair)
                continue
            polynomial, content = primitive(saturate(resultant, forbidden_a))
            factors.setdefault((polynomial, str(content)), []).append(pair)
    return {
        "identically_zero_equations": {omitted: [str(pairs) for pairs, poly in group if not poly]
                                         for omitted, group in forms.items()},
        "zero_resultants": first_zero,
        "unique_saturated_resultants": [
            {"primitive": key[0], "content": key[1], "pairs": pairs}
            for key, pairs in factors.items()
        ],
    }


FORBIDDEN_A = (0, -1, 0, 1)


@cache
def necessary(left, right):
    data = resultant_b(left, right)
    if not data:
        return (), frozenset()
    polynomial, content = primitive(saturate(data, FORBIDDEN_A))
    assert content.denominator == 1
    return polynomial, frozenset(prime_divisors(content))


@cache
def intersection(left, right):
    if not left:
        return right, frozenset()
    if not right:
        return left, frozenset()
    if left == (1,) or right == (1,):
        return (1,), frozenset()
    common = poly_gcd(left, right)
    f, f_remainder = divide(left, common)
    g, g_remainder = divide(right, common)
    assert not f_remainder and not g_remainder
    assert all(c.denominator == 1 for c in f + g)
    return common, frozenset(prime_divisors(resultant(f, g)))


def combine(left, right, exceptions):
    common, possible = intersection(*sorted((left, right)))
    exceptions.update(possible)
    return common


def generic_a():
    forms = equations()
    forms = {omitted: [remove_forbidden_b(polynomial) for _, polynomial in group]
             for omitted, group in forms.items()}
    exceptions = set()
    surviving = []
    for i, first in enumerate(forms[0]):
        for j, second in enumerate(forms[1]):
            pair_constraint, primes = necessary(first, second)
            exceptions.update(primes)
            if pair_constraint != (1,):
                surviving.append((i, j, pair_constraint))
    sizes = [len(surviving)]
    for omitted in (4, 3, 5):
        refined = set()
        for i, j, previous in surviving:
            for added in forms[omitted]:
                a = previous
                for fixed in (forms[0][i], forms[1][j]):
                    next_constraint, primes = necessary(fixed, added)
                    exceptions.update(primes)
                    a = combine(a, next_constraint, exceptions)
                    if a == (1,):
                        break
                if a != (1,):
                    refined.add((i, j, a))
        surviving = sorted(refined)
        sizes.append(len(surviving))
    return {
        "characteristics_requiring_separate_check": sorted(exceptions),
        "remaining_pair_branches": sizes,
        "generic_a": [{"polynomial": a, "pairs": [(i, j) for i, j, other in surviving if a == other]}
                      for a in sorted(set(a for _, _, a in surviving))],
    }


if __name__ == "__main__":
    import sys
    routine = analyze if "--pairs" in sys.argv else generic_a
    print(json.dumps(routine(), indent=2))

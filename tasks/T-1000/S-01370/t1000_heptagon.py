"""Exact determinants for the 15 matchings of the nonidentity seventh roots."""

from collections import Counter
from itertools import permutations
import json


def matchings(labels):
    if not labels:
        yield ()
        return
    head, *rest = labels
    for i, partner in enumerate(rest):
        for pairs in matchings(rest[:i] + rest[i + 1 :]):
            yield ((head, partner), *pairs)


def determinant_polynomial(pairs):
    """Use rows (1, z**a + z**b, z**(a+b)), and z**7 = 1."""
    terms = [0] * 7
    for i, j, k in permutations(range(3)):
        sign = 1 if (i, j, k) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1
        for exponent in pairs[j]:
            terms[(exponent + sum(pairs[k])) % 7] += sign
    return tuple(value - terms[6] for value in terms[:6])


def integer_determinant(matrix):
    order = range(len(matrix))
    total = 0
    for permutation in permutations(order):
        inversions = sum(permutation[i] > permutation[j] for i in order for j in range(i + 1, len(matrix)))
        term = (-1) ** inversions
        for row, col in enumerate(permutation):
            term *= matrix[row][col]
        total += term
    return total


def cyclotomic_norm(polynomial):
    """The determinant of multiplication in Z[z]/(1+z+...+z**6)."""
    columns = []
    for offset in range(6):
        expanded = [0] * 7
        for i, coefficient in enumerate(polynomial):
            expanded[(i + offset) % 7] = coefficient
        columns.append(tuple(value - expanded[6] for value in expanded[:6]))
    return integer_determinant(list(zip(*columns)))


def polynomial_remainder(dividend, divisor, prime):
    work = [value % prime for value in dividend]
    while work and work[-1] == 0:
        work.pop()
    inverse_lead = pow(divisor[-1], -1, prime)
    while len(work) >= len(divisor):
        offset = len(work) - len(divisor)
        coefficient = work[-1] * inverse_lead
        for i, value in enumerate(divisor):
            work[offset + i] = (work[offset + i] - coefficient * value) % prime
        while work and work[-1] == 0:
            work.pop()
    return work


def polynomial_gcd(left, right, prime):
    left = list(left)
    right = [value % prime for value in right]
    while right and right[-1] == 0:
        right.pop()
    while right:
        left, right = right, polynomial_remainder(left, right, prime)
    inverse_lead = pow(left[-1], -1, prime)
    return tuple(value * inverse_lead % prime for value in left)


def prime_divisors(value):
    divisors = []
    candidate = 2
    while candidate * candidate <= value:
        if value % candidate == 0:
            divisors.append(candidate)
            while value % candidate == 0:
                value //= candidate
        candidate += 1
    if value > 1:
        divisors.append(value)
    return divisors


def scaling_orbits(records):
    unassigned = {pairs: (polynomial, norm) for pairs, polynomial, norm in records}
    orbits = []
    while unassigned:
        representative = next(iter(unassigned))
        polynomial, norm = unassigned[representative]
        orbit = {
            tuple(sorted(tuple(sorted((factor * a % 7, factor * b % 7))) for a, b in representative))
            for factor in range(1, 7)
        }
        for pairs in orbit:
            _, member_norm = unassigned.pop(pairs)
            assert member_norm == norm
        orbits.append((representative, len(orbit), polynomial, norm))
    return orbits


def classify_heptagon():
    standard = ((1, 6), (2, 5), (3, 4))
    records = []
    for pairs in matchings(range(1, 7)):
        polynomial = determinant_polynomial(pairs)
        norm = cyclotomic_norm(polynomial)
        records.append((pairs, polynomial, norm))
    assert len(records) == 15
    assert [pairs for pairs, polynomial, norm in records if norm == 0] == [standard]
    assert next(polynomial for pairs, polynomial, _ in records if pairs == standard) == (0,) * 6

    exceptional = sorted({prime for _, _, norm in records if norm for prime in prime_divisors(abs(norm))} - {7})
    reductions = {}
    for prime in exceptional:
        reductions[prime] = {
            str(pairs): polynomial_gcd([1] * 7, polynomial, prime)
            for pairs, polynomial, norm in records
            if norm and norm % prime == 0
        }
        assert all(len(gcd) > 1 for gcd in reductions[prime].values())
    return records, Counter(norm for _, _, norm in records), reductions


if __name__ == '__main__':
    rows, norms, reductions = classify_heptagon()
    assert dict(norms) == {0: 1, 7**3: 9, 7**5: 3, 2**6 * 7**3: 2}
    assert set(reductions) == {2}
    assert set(reductions[2]) == {"((1, 3), (2, 6), (4, 5))", "((1, 5), (2, 3), (4, 6))"}
    assert all(gcd == (1,) * 7 for gcd in reductions[2].values())
    print(json.dumps({"ok": True, "orbits": scaling_orbits(rows), "norms": norms, "reductions": reductions}))

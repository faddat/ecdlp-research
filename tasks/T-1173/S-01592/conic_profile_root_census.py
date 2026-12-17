"""Exact deletion-profile counts in O(q log q) finite-field operations."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product
import json
from math import comb

from conic_center_moments import KINDS, exact_counts
from conic_pair_census import MARKS, pair_census
from shared_edge_modular import Extension, Poly, Prime
from t1000_centers import prime_power
from two_matching_generic import add, charts, matchings, mul, neg, sub


@cache
def chart_equations():
    equations = []
    for points in charts().values():
        brackets = []
        chords = {}
        for i, j in combinations(range(7), 2):
            x, y = points[i]
            u, v = points[j]
            brackets.append(sub(mul(x, v), mul(y, u)))
            chords[i, j] = (mul(x, u), neg(add(mul(x, v), mul(y, u))), mul(y, v))
        tests = []
        for deletion in range(7):
            row = []
            for matching in matchings(tuple(i for i in range(7) if i != deletion)):
                a, b, c = (chords[edge] for edge in matching)
                determinant = add(*(
                    mul(a[k], sub(mul(b[(k + 1) % 3], c[(k + 2) % 3]),
                                  mul(b[(k + 2) % 3], c[(k + 1) % 3])))
                    for k in range(3)
                ))
                row.append(determinant)
            tests.append(tuple(row))
        equations.append((brackets, tests))
    return tuple(equations)


def finite_field(q):
    p, degree = prime_power(q)
    if degree == 1:
        return Prime(p), range(p)

    ring = Poly(Prime(p))
    x = (0, 1)
    modulus = None
    for coefficients in product(range(p), repeat=degree):
        if not coefficients[0]:
            continue
        trial = (*coefficients, 1)
        power = x
        for _ in range(degree // 2):
            power = ring.powmod(power, p, trial)
            if len(ring.gcd(trial, ring.add(power, ring.neg(x)))) > 1:
                # A reducible degree-d polynomial has an irreducible factor of
                # degree at most d/2, detected at that corresponding power.
                break
        else:
            assert ring.powmod(x, q, trial) == x
            modulus = trial
            break
    assert modulus is not None
    return Extension(ring, modulus), (ring.trim(t) for t in product(range(p), repeat=degree))


def evaluate_first(ring, polynomial, powers):
    field = ring.f
    coefficients = [field.zero] * (1 + max((j for _, j in polynomial), default=-1))
    for (i, j), coefficient in polynomial.items():
        term = field.mul(field.const(coefficient), powers[i])
        coefficients[j] = field.add(coefficients[j], term)
    return ring.trim(coefficients)


def accumulate_roots(ring, cells, roots, increments):
    """Split disjoint root cells and add the indicated counts on a new locus."""
    split = []
    for old, counts in cells:
        overlap = ring.gcd(old, roots)
        if len(overlap) == 1:
            split.append((old, counts))
            continue
        remaining = ring.quotient(old, overlap)
        roots = ring.quotient(roots, overlap)
        if len(remaining) > 1:
            split.append((remaining, counts))
        split.append((overlap, tuple(a + b for a, b in zip(counts, increments))))
    if len(roots) > 1:
        split.append((roots, increments))
    return split


def chart_census(ring, parameters, brackets, tests, *, ordered=False):
    q, field = ring.f.size, ring.f
    variable = (field.zero, field.one)
    maximum_degree = max(i for poly in (*brackets, *(f for row in tests for f in row))
                         for i, _ in poly)
    histogram = Counter()

    @cache
    def rational_roots(poly):
        if len(poly) <= 2:
            return poly
        power = ring.powmod(variable, q, poly)
        return ring.gcd(poly, ring.add(power, ring.neg(variable)))

    for a in parameters:
        powers = [field.one]
        for _ in range(maximum_degree):
            powers.append(field.mul(powers[-1], a))
        invalid = ring.one
        for bracket in brackets:
            poly = evaluate_first(ring, bracket, powers)
            if not poly:
                break
            if len(poly) > 1:
                invalid = ring.lcm(invalid, rational_roots(ring.monic(poly)))
        else:
            baseline = [0] * 7
            indexed = defaultdict(lambda: [0] * 7)
            for deletion, row in enumerate(tests):
                for test in row:
                    poly = evaluate_first(ring, test, powers)
                    if not poly:
                        baseline[deletion] += 1
                    elif len(poly) > 1:
                        indexed[ring.monic(poly)][deletion] += 1

            cells = []
            for poly, counts in indexed.items():
                roots = rational_roots(poly)
                surviving = ring.quotient(roots, ring.gcd(roots, invalid))
                if len(surviving) > 1:
                    cells = accumulate_roots(ring, cells, surviving, tuple(counts))
            outside = q - (len(invalid) - 1)
            for cell, counts in cells:
                cardinality = len(cell) - 1
                outside -= cardinality
                key = tuple(a + b for a, b in zip(baseline, counts))
                histogram[key if ordered else tuple(sorted(key))] += cardinality
            assert outside >= 0
            if outside:
                key = tuple(baseline if ordered else sorted(baseline))
                histogram[key] += outside
    return histogram


def root_census(q):
    field, values = finite_field(q)
    parameters = tuple(values)
    ring = Poly(field)
    group_size = q * (q * q - 1)
    first, expected_pairs = exact_counts(q)
    occurrences = Counter()
    sizes = {}
    for name, multiplicity, (brackets, tests) in zip(KINDS, MARKS, chart_equations()):
        normalized = chart_census(ring, parameters, brackets, tests)
        sizes[name] = sum(normalized.values())
        assert sizes[name] * group_size == multiplicity * expected_pairs[name]
        for key, times in normalized.items():
            occurrences[key] += Fraction(times * group_size, multiplicity)

    result = {}
    for key, count in occurrences.items():
        number = count / comb(sum(key), 2)
        assert number.denominator == 1
        result[key] = int(number)
    one = first - sum(sum(key) * count for key, count in result.items())
    zero = comb(q + 1, 7) - one - sum(result.values())
    assert min(zero, one) >= 0
    if zero:
        result[(0,) * 7] = zero
    if one:
        result[(0,) * 6 + (1,)] = one
    return dict(sorted(result.items())), sizes


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=int)
    parser.add_argument("--full", action="store_true", help="Compare through q=169")
    args = parser.parse_args(argv)
    if args.field:
        q = args.field
        if q < 7 or not prime_power(q):
            parser.error("--field must be a prime power at least 7")
        raw, sizes = root_census(q)
        return {"ok": True, "field": q, "chart_sizes": sizes,
                "profiles": sorted(raw.items()),
                "third_numerator": sum(comb(sum(key), 3) * count for key, count in raw.items())}

    fields = [q for q in range(7, 42 if args.full else 32) if prime_power(q)]
    fields += [64, 81, 101, 128, 169] if args.full else [64, 81]
    for q in fields:
        assert root_census(q) == pair_census(q), q
    result, _ = root_census(17)
    return {"ok": True, "fields": fields, "q17_profiles": len(result),
            "q17_third_numerator": sum(comb(sum(key), 3) * n for key, n in result.items())}


if __name__ == "__main__":
    print(json.dumps(main(), separators=(",", ":")))

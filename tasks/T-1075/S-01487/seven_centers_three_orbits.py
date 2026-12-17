"""Classify the exact-seven extensions with a three-center deletion in characteristic zero."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
import json

from odd_involution_symbolic import add, sub, neg, prime_divisors
from shared_edge_generic import ResidueField
from shared_edge_nonminimal_groups import chart_id
from seven_centers_three_chart import old_chart, pairings, run as enumerate_z
from t1022_odd_symbolic_scratch import resultant


class RationalCoordinateField(ResidueField):
    add = staticmethod(add)
    sub = staticmethod(sub)
    neg = staticmethod(neg)


def coordinates(field, point):
    u, v = point
    u, v = field.reduce(u), field.reduce(v)
    if not v:
        assert u
        return None
    return field.mul(u, field.inverse(v))


def witnesses(field, points, track_nonzero=False):
    m = field.mul

    def chord(a, b):
        return (m(a[1], b[1]), field.neg(field.add(m(a[0], b[1]), m(a[1], b[0]))), m(a[0], b[0]))

    def cross(a, b):
        return tuple(field.sub(m(a[i], b[j]), m(a[j], b[i])) for i, j in ((1, 2), (2, 0), (0, 1)))

    def dot(a, b):
        return field.add(field.add(m(a[0], b[0]), m(a[1], b[1])), m(a[2], b[2]))

    def determinant(matching):
        a, b, c = (chord(points[i], points[j]) for i, j in matching)
        return dot(cross(a, b), c)

    nonzero = field.nonzero if track_nonzero else bool
    return [tuple(matching for matching in pairings(tuple(j for j in range(7) if j != i))
                  if not nonzero(determinant(matching)))
            for i in range(7)]


def normalized_pairs(field, points, catalog):
    def mate_table(matching):
        return {k: v for pair in matching for k, v in (pair, pair[::-1])}

    def bracket(p, q):
        return field.sub(field.mul(p[0], q[1]), field.mul(p[1], q[0]))

    zs = set()
    for omitted, matchings in enumerate(catalog):
        if len(matchings) != 3:
            continue
        for first, second in permutations(matchings, 2):
            A, B = mate_table(first), mate_table(second)
            for i in A:
                # The colored alternating cycle has order 0-1-4-5-3-2-0.
                zero = i
                one = A[zero]
                four = B[one]
                five = A[four]
                three = B[five]
                two = A[three]
                assert B[two] == zero
                infinity, origin, unity = points[zero], points[one], points[two]
                upper, lower = bracket(unity, infinity), bracket(unity, origin)

                def normalized(j):
                    p = points[j]
                    return coordinates(field, (field.mul(upper, bracket(p, origin)),
                                               field.mul(lower, bracket(p, infinity))))

                z, w = normalized(five), normalized(omitted)
                zz = field.mul(z, z)
                D = field.add(field.sub(zz, z), (1,))
                inverse = field.inverse(D)
                assert normalized(three) == field.mul(zz, inverse)
                assert normalized(four) == field.mul(z, inverse)
                zs.add((z, w))
    return zs


def certify_cyclotomic_model(old_points):
    field = RationalCoordinateField((1, -1, 1, -1, 1))
    z, z_cubed = (0, 1), (0, 0, 0, 1)
    w = field.mul(add(z, z_cubed), field.inverse(add((1,), z_cubed)))
    points = (*old_points, (w, (1,)))
    for (u, v), (x, y) in combinations(points, 2):
        assert field.nonzero(sub(field.mul(u, y), field.mul(v, x)))
    rows = witnesses(field, points, track_nonzero=True)
    assert sorted(len(row) for row in rows) == [0, 0, 0, 0, 1, 3, 3]
    charts = normalized_pairs(field, points, rows)
    assert len(charts) == 72
    for (a, b), (a2, b2) in combinations(sorted(charts), 2):
        assert field.nonzero(sub(a, a2)) or field.nonzero(sub(b, b2))
    assert field.exceptions == {2, 5, 11}


def run():
    entries = []
    registry = {}
    for cell in enumerate_z()['special_exact_seven']:
        polynomial = cell['z_polynomial']
        field = RationalCoordinateField(polynomial)
        for item in cell['extensions']:
            w = coordinates(field, item['directions'][0][0])
            key = polynomial, tuple(str(c) for c in w)
            assert key not in registry
            registry[key] = len(entries)
            entries.append((key, item['profile']))
    assert len(entries) == 90
    old_points = old_chart()[0]
    certify_cyclotomic_model(old_points)
    orbit_registry = {}
    for i, (key, profile) in enumerate(entries):
        if i in orbit_registry:
            continue
        polynomial, w_strings = key
        field = RationalCoordinateField(polynomial)
        w_coefficients = tuple(Fraction(c) for c in w_strings)
        for coefficient in w_coefficients:
            field.exceptions |= prime_divisors(coefficient.denominator)
        points = (*old_points, (w_coefficients, (1,)))
        for (u, v), (x, y) in combinations(points, 2):
            assert field.nonzero(sub(field.mul(u, y), field.mul(v, x)))
        catalog = witnesses(field, points, track_nonzero=True)
        assert tuple(sorted(len(r) for r in catalog if r)) == profile
        charts = normalized_pairs(field, points, catalog)
        for (z, w), (z2, w2) in combinations(sorted(charts), 2):
            assert field.nonzero(sub(z, z2)) or field.nonzero(sub(w, w2))
        ids = Counter(registry[chart_id(field, z, w)] for z, w in charts)
        d = profile.count(3)
        stabilizer_order, remainder = divmod(36 * d, len(charts))
        assert remainder == 0
        z = field.reduce((0, 1))
        D = add(sub(field.mul(z, z), z), (1,))
        denominator = field.mul(z, sub((1,), z))
        invariant = field.mul(field.mul(field.mul(D, D), D),
                              field.inverse(field.mul(denominator, denominator)))
        invariant_polynomial, _ = chart_id(field, invariant, invariant)
        z_from_invariant = None
        if len(invariant_polynomial) == 4:
            _, z_from_invariant = chart_id(field, invariant, z)
            for coefficient in z_from_invariant:
                field.exceptions |= prime_divisors(Fraction(coefficient).denominator)
        derivative = tuple(i * invariant_polynomial[i] for i in range(1, len(invariant_polynomial)))
        field.exceptions |= prime_divisors(resultant(invariant_polynomial, derivative))
        report = {
            'representative_index': i,
            'profile': profile,
            'z_polynomial': polynomial,
            'w_value': w_strings,
            'entry_ids': sorted(ids.items()),
            'geometric_chart_count': len(charts),
            'stabilizer_order': stabilizer_order,
            'marked_moduli_polynomial': invariant_polynomial,
            'z_from_marked_moduli': z_from_invariant,
            'tracked_primes': sorted(field.exceptions),
        }
        assert sum(ids.values()) == len(charts)
        for j in ids:
            assert j not in orbit_registry
            orbit_registry[j] = report
    reports = {r['representative_index']: r for r in orbit_registry.values()}
    assert len(orbit_registry) == len(entries)
    return sorted(reports.values(), key=lambda item: (item['profile'], item['representative_index']))


if __name__ == '__main__':
    print(json.dumps({'ok': True, 'orbits': run()}, separators=(',', ':')))

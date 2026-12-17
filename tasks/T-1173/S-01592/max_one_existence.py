"""Local searches and determinant certificates for max-one deletion profiles."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
import json
from math import gcd

from seven_centers_three_chart import normalized_direction
from seven_centers_three_chart_binary import GF2Power
from seven_centers_three_specialization import PrimePoly
from t1022_odd_symbolic_scratch import add, mul, negative, pairings, prime_factors


MATCHINGS = tuple(pairings(range(6)))
PAIRS = {
    (omitted, mate): tuple(pairings(tuple(i for i in range(6) if i not in (omitted, mate))))
    for omitted, mate in combinations(range(6), 2)
}


class IntegerCoordinates:
    zero = 0
    one = 1

    @staticmethod
    def add(a, b):
        return a + b

    @staticmethod
    def mul(a, b):
        return a * b

    @staticmethod
    def sub(a, b):
        return a - b

    @staticmethod
    def normalize(direction):
        u, v = direction
        common = gcd(u, v)
        if (v or u) < 0:
            common = -common
        return u // common, v // common


class FunctionCoordinates(PrimePoly):
    zero = ()
    one = (1,)


class RationalFunctionCoordinates:
    zero = ()
    one = (1,)
    add = staticmethod(add)
    mul = staticmethod(mul)
    normalize = staticmethod(normalized_direction)

    @staticmethod
    def sub(a, b):
        return add(a, negative(b))


def chord(k, a, b):
    u, v = a
    s, t = b
    return k.mul(v, t), k.sub(k.zero, k.add(k.mul(u, t), k.mul(v, s))), k.mul(u, s)


def cross(k, a, b):
    return tuple(k.sub(k.mul(a[i], b[j]), k.mul(a[j], b[i])) for i, j in ((1, 2), (2, 0), (0, 1)))


def dot(k, a, b):
    u, v, w = (k.mul(x, y) for x, y in zip(a, b))
    return k.add(u, k.add(v, w))


def lines(k, points):
    return {(i, j): chord(k, points[i], points[j]) for i, j in combinations(range(len(points)), 2)}


def determinant_rows(k, points):
    all_lines = lines(k, points)
    rows = []
    for omitted in range(len(points)):
        face = tuple(i for i in range(len(points)) if i != omitted)
        row = []
        for matching in MATCHINGS:
            a, b, c = (all_lines[face[i], face[j]] for i, j in matching)
            row.append(dot(k, cross(k, a, b), c))
        rows.append(row)
    return rows


def profile(k, points):
    assert len(set(map(k.normalize, points))) == 7
    return tuple(sum(not v for v in row) for row in determinant_rows(k, points))


def directions_from_sextet(k, points):
    all_lines = lines(k, points)
    old_matches = sum(not dot(k, cross(k, all_lines[a], all_lines[b]), all_lines[c]) for a, b, c in MATCHINGS)
    if old_matches != 1:
        return
    outside = defaultdict(list)
    old = set(points)
    for (a, b), partitions in PAIRS.items():
        for c, d in partitions:
            X, Y, Z = cross(k, all_lines[c], all_lines[d])
            for omitted, mate in ((a, b), (b, a)):
                u, v = points[mate]
                direction = k.normalize((k.sub(k.mul(v, X), k.mul(u, Y)), k.sub(k.mul(v, Y), k.mul(u, Z))))
                if direction not in old:
                    outside[direction].append(omitted)
    for direction, labels in outside.items():
        if len(set(labels)) == len(labels) and len(labels) < 5:
            yield len(labels) + 1, (*points, direction)


def marked_sextet(k, a, b):
    ratio = k.normalize((k.mul(a[0], b[1]), k.mul(a[1], b[0])))
    points = ((k.one, k.zero), (k.zero, k.one), (k.one, k.one), a, b, ratio)
    if len(set(points)) == 6:
        return points


def rational_parameters(height):
    values = {Fraction(u, v) for u, v in product(range(-height, height + 1), range(1, height + 1))}
    values.difference_update((0, 1))
    return [(x.numerator, x.denominator) for x in sorted(values, key=lambda x: (max(abs(x.numerator), x.denominator), x))]


def function_parameters(p, degree):
    k = FunctionCoordinates(p)
    polynomials = {k.trim(cs) for cs in product(range(p), repeat=degree + 1)}
    parameters = {k.normalize((u, v)) for u, v in product(polynomials, polynomials) if u and v and u != v}
    return sorted(parameters, key=lambda x: (max(map(len, x)), sum(map(len, x)), x))


def search(k, parameters, wanted):
    found = {}
    for a, b in product(parameters, repeat=2):
        points = marked_sextet(k, a, b)
        if points is None:
            continue
        for count, seven in directions_from_sextet(k, points):
            if count in wanted and count not in found:
                witness = profile(k, seven)
                assert max(witness) == 1 and sum(witness) == count
                found[count] = (seven, witness)
                yield count, seven, witness
                if wanted <= set(found):
                    return


def bad_reduction_primes(points):
    field = IntegerCoordinates()
    brackets = [u * y - v * x for (u, v), (x, y) in combinations(points, 2)]
    assert all(brackets)
    determinants = determinant_rows(field, points)
    nonzero = [*brackets, *(v for row in determinants for v in row if v)]
    return sorted({p for v in nonzero for p in prime_factors(v)})


def bad_function_reduction_primes(points):
    k = RationalFunctionCoordinates()
    brackets = [k.sub(k.mul(u, y), k.mul(v, x)) for (u, v), (x, y) in combinations(points, 2)]
    assert all(brackets)
    determinants = determinant_rows(k, points)
    nonzero = [*brackets, *(v for row in determinants for v in row if v)]
    return sorted({p for v in nonzero for p in prime_factors(gcd(*v))})


def examples():
    k = RationalFunctionCoordinates()
    base = (((1,), ()), ((), (1,)), ((1,), (1,)))
    t = (0, 1)
    t2 = (0, 0, 1)
    a = (*base, ((2,), (1,)), (t, (1,)), ((2,), t))
    c = (*base, ((-1,), (1,)), (t, (1,)), ((-1,), t))
    u = (*base, (t, (1,)), ((1,), t), (t2, (1,)))
    universal_models = {
        0: (*base, *(((0,) * e + (1,), (1,)) for e in (1, 2, 4, 8))),
        1: (*u, ((0,) * 16 + (1,), (1,))),
        2: (*a, ((0, -2), (2, -4, 1))),
        3: (*a, ((2, 2), (2, 1))),
        4: (*base, (t, (1,)), ((1, -1), (1,)), (t, (1, -1)), ((0, 2, -1), (1,))),
        5: (*c, ((1, 1), (1, -1))),
    }
    bad_expected = {0: [], 1: [], 2: [2], 3: [2, 3], 4: [2], 5: [2]}
    universal_records = {}
    for r, points in universal_models.items():
        witnesses = profile(k, points)
        assert max(witnesses) <= 1 and sum(witnesses) == r
        bad = bad_function_reduction_primes(points)
        assert bad == bad_expected[r]
        universal_records[r] = {'points': points, 'deletions': witnesses, 'bad_primes': bad}

    exceptional_models = {
        (2, 2): (*u, (t2, (1, 0, 1, 1))),
        (2, 3): (*u, ((0, 0, 0, 1), (1, 1, 0, 1))),
        (2, 5): (*u, (t2, (1, 1, 1))),
        (3, 3): (*c, ((1, -1), (1, 1))),
    }
    exception_records = {}
    for (p, r), points in exceptional_models.items():
        field = FunctionCoordinates(p)
        points = tuple(tuple(field.trim(f) for f in point) for point in points)
        witnesses = profile(field, points)
        assert max(witnesses) == 1 and sum(witnesses) == r
        exception_records.setdefault(p, {})[r] = {'points': points, 'deletions': witnesses}

    finite_models = {5: (0, 1, 2, 17, 19, 21, 32), 6: (0, 1, 2, 12, 31, 42, 64)}
    finite_records = {}
    for d, points in finite_models.items():
        field = GF2Power(d)
        assert field.determinant_profile(points) == (1, 1, 1, 1)
        finite_records[d] = {'points': points, 'modulus': field.modulus}

    rational = {
        0: (-4, -3, 0, 1, 2, 4),
        1: (-4, -2, -1, 0, 1, 3),
        2: (-5, 0, 1, 2, 3, 5),
        3: (-4, -3, -2, 0, 1, 2),
        4: (-5, 0, 1, 3, 4, 5),
        5: (0, 1, -1, (-3, 2), (2, 3), (-1, 5)),
    }
    rational_records = {}
    for r, points in rational.items():
        homogeneous = ((1, 0), *(x if isinstance(x, tuple) else (x, 1) for x in points))
        witnesses = profile(IntegerCoordinates(), homogeneous)
        assert max(witnesses) <= 1 and sum(witnesses) == r
        rational_records[r] = {'points': homogeneous, 'deletions': witnesses,
                               'bad_primes': bad_reduction_primes(homogeneous)}

    return {
        'ok': True,
        'rational_models': rational_records,
        'universal_function_field_models': universal_records,
        'exceptional_function_field_models': exception_records,
        'binary_four_positive_models': finite_records,
    }


if __name__ == '__main__':
    print(json.dumps(examples(), separators=(',', ':')))

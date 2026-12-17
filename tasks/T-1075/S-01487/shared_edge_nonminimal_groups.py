"""Classify the generic nonminimal shared-edge charts by exact arithmetic."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations
import json
from pathlib import Path

from odd_involution_symbolic import add, sub, neg, scale, primitive, prime_divisors
from shared_edge_generic import ResidueField


def pairings(items):
    if not items:
        yield ()
        return
    head, *rest = items
    for i, partner in enumerate(rest):
        for remaining in pairings(rest[:i] + rest[i + 1 :]):
            yield ((head, partner), *remaining)


class Configuration:
    def __init__(self, polynomial, b):
        self.field = ResidueField(polynomial)
        self.a = self.field.reduce((0, 1))
        self.b = self.field.reduce(b)
        self.finite = ((), self.a, self.b, (1,), self.field.mul(self.a, self.b), self.field.inverse(self.a))
        self.points = (((1,), ()), *((value, (1,)) for value in self.finite))

    def bracket(self, p, q):
        m = self.field.mul
        return sub(m(p[0], q[1]), m(p[1], q[0]))

    def normalize(self, src):
        infinity, zero, one = (self.points[i] for i in src)
        upper, lower = self.bracket(one, infinity), self.bracket(one, zero)
        m = self.field.mul
        return tuple((m(upper, self.bracket(p, zero)), m(lower, self.bracket(p, infinity)))
                     for p in self.points)

    def stabilizers(self):
        result = []
        for src in permutations(range(7), 3):
            image = self.normalize(src)
            permutation = []
            for p in image:
                targets = [i for i, q in enumerate(self.points) if not self.bracket(p, q)]
                if not targets:
                    break
                (target,) = targets
                permutation.append(target)
            if len(permutation) == 7:
                result.append(tuple(permutation))
        return result

    def permutation_of_matrix(self, matrix):
        a, b, c, d = matrix
        m = self.field.mul
        result = []
        for u, v in self.points:
            image = (add(m(a, u), m(b, v)), add(m(c, u), m(d, v)))
            (index,) = (i for i, p in enumerate(self.points) if not self.bracket(image, p))
            result.append(index)
        return tuple(result)

    def matching_catalog(self):
        m = self.field.mul

        def chord(i, j):
            (x, y), (u, v) = self.points[i], self.points[j]
            return m(x, u), add(m(x, v), m(y, u)), m(y, v)

        def cross(a, b):
            return tuple(sub(m(a[i], b[j]), m(a[j], b[i])) for i, j in ((1, 2), (2, 0), (0, 1)))

        def dot(a, b):
            return add(add(m(a[0], b[0]), m(a[1], b[1])), m(a[2], b[2]))

        def determinant(matching):
            a, b, c = (chord(*edge) for edge in matching)
            return dot(cross(a, b), c)

        return [tuple(pairs for pairs in pairings(tuple(i for i in range(7) if i != omitted))
                      if not self.field.nonzero(determinant(pairs))) for omitted in range(7)]

    def chart_pairs(self, rows):
        result = set()
        count = 0
        for i, j in permutations(range(7), 2):
            for left in rows[i]:
                for right in rows[j]:
                    common = set(left).intersection(right)
                    if not common:
                        continue
                    (edge,) = common
                    graph = defaultdict(list)
                    for a, b in (*left, *right):
                        if (a, b) != edge:
                            graph[a].append(b)
                            graph[b].append(a)
                    path = [i]
                    while len(path) < 5:
                        (next_point,) = [t for t in graph[path[-1]] if len(path) < 2 or t != path[-2]]
                        assert next_point not in path
                        path.append(next_point)
                    assert path[-1] == j
                    for x, y in (edge, edge[::-1]):
                        points = self.normalize((y, x, path[2]))

                        def label(k):
                            u, v = points[k]
                            return self.field.mul(u, self.field.inverse(v))

                        a, b = label(path[0]), label(path[1])
                        result.add((a, b))
                        count += 1
                        assert label(path[3]) == self.field.mul(a, b) and label(path[4]) == self.field.inverse(a)
        return result, count


def coordinates_in_basis(basis, value, n):
    def coefficient(polynomial, degree):
        return Fraction(polynomial[degree]) if degree < len(polynomial) else Fraction(0)

    matrix = [[coefficient(p, i) for p in (*basis, value)] for i in range(n)]
    for j in range(len(basis)):
        swap = next(i for i in range(j, n) if matrix[i][j])
        matrix[j], matrix[swap] = matrix[swap], matrix[j]
        divisor = matrix[j][j]
        matrix[j] = [x / divisor for x in matrix[j]]
        for i in range(n):
            if i != j:
                multiple = matrix[i][j]
                matrix[i] = [x - multiple * y for x, y in zip(matrix[i], matrix[j])]
    if any(row[-1] for row in matrix[len(basis) :]):
        return None
    result = [row[-1] for row in matrix[:len(basis)]]
    while result and not result[-1]:
        result.pop()
    return tuple(result)


def chart_id(field, a, b):
    basis = [(1,)]
    value = a
    dimension = len(field.polynomial) - 1
    while (relation := coordinates_in_basis(basis, value, dimension)) is None:
        basis.append(value)
        value = field.mul(value, a)
    polynomial, _ = primitive(neg(relation) + (0,) * (len(basis) - len(relation)) + (1,))
    b_coordinates = coordinates_in_basis(basis, b, dimension)
    assert b_coordinates is not None
    return polynomial, tuple(str(x) for x in b_coordinates)


def run(observations=None):
    if observations is None:
        path = Path(__file__).with_name('shared_edge_all_positive_generic.json')
        observations = json.loads(path.read_text(encoding="utf-8-sig"))
    entries = observations['positive_nonminimal']
    registry = {(tuple(item['a_min']), tuple(item['b'])): i for i, item in enumerate(entries)}
    assert len(registry) == len(entries) == 22
    scenarios = []
    for i, item in enumerate(entries):
        b_coefficients = tuple(Fraction(x) for x in item['b'])
        config = Configuration(item['a_min'], b_coefficients)
        field = config.field
        for coefficient in b_coefficients:
            field.exceptions |= prime_divisors(coefficient.denominator)
        assert all(field.nonzero(config.bracket(p, q)) for p, q in combinations(config.points, 2))
        rows = config.matching_catalog()
        assert [len(row) for row in rows] == item['counts']
        stabilizer = config.stabilizers()
        charts, markings = config.chart_pairs(rows)
        assert markings == len(charts) * len(stabilizer)
        for (a, b), (a2, b2) in combinations(sorted(charts), 2):
            assert field.nonzero(sub(a, a2)) or field.nonzero(sub(b, b2))
        ids = Counter()
        for a, b in charts:
            j = registry[chart_id(field, a, b)]
            ids[j] += 1
            if 12 <= i < 16:
                original_u = sub(config.a, field.inverse(config.a))
                image_u = sub(a, field.inverse(a))
                original_sign = 1 if i < 14 else -1
                image_sign = 1 if j < 14 else -1
                assert scale(original_u, original_sign) == scale(image_u, image_sign)
        expected_indices = range(12) if i < 12 else range(12, 16) if i < 16 else range(16, 22)
        assert ids == {j: 2 for j in expected_indices}
        assert len(stabilizer) == (2 if i < 12 else 3)
        one = (1,)
        if i == 0:
            matrix = (one, sub(config.a, (2,)), config.a, (-1,))
        elif i == 12:
            minus_ab = neg(field.mul(config.a, config.b))
            matrix = (one, minus_ab, config.a, minus_ab)
        elif i == 16:
            omega_squared = field.mul(config.a, config.a)
            matrix = (omega_squared, scale(omega_squared, 2), one, (-1,))
        else:
            matrix = None
        if matrix is not None:
            generator = config.permutation_of_matrix(matrix)
            assert generator in stabilizer and generator != tuple(range(7))
        scenarios.append({
            "i": i,
            "stabilizer": stabilizer,
            "chart_count": len(charts),
            "membership": sorted(ids.items()),
            "tracked_primes": sorted(field.exceptions),
        })
    tracked = {p for item in scenarios for p in item['tracked_primes']}
    assert tracked == {2, 3, 7, 13} and tracked <= set(observations['exceptions'])
    return scenarios


if __name__ == '__main__':
    print(json.dumps({"ok": True, "scenarios": run()}, separators=(',', ':')))

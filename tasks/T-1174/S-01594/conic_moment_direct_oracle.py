"""Direct chord-incidence oracle for conic-center threshold moments over small fields."""

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
import json
from math import comb

from t1000_centers import Field, prime_power


def projective_plane(order):
    yield from ((1, b, c) for b in range(order) for c in range(order))
    yield from ((0, 1, c) for c in range(order))
    yield (0, 0, 1)


def cross(field, a, b):
    m, s = field.mul, field.sub
    return tuple(s[m[a[i]][b[j]]][m[a[j]][b[i]]] for i, j in ((1, 2), (2, 0), (0, 1)))


def incident(field, line, point):
    m, add = field.mul, field.add
    a, b, c = line
    x, y, z = point
    return not add[add[m[a][x]][m[b][y]]][m[c][z]]


@dataclass
class MomentTotals:
    population: int
    first_exact: list
    product_exact: list

    def threshold(self, c, d=None):
        """Integer totals and exact expectations for R_c=number of centers with k≥c."""
        if d is None:
            d = c
        if min(c, d) < 0:
            raise ValueError('thresholds must be nonnegative')
        first_c = sum(self.first_exact[c:])
        first_d = sum(self.first_exact[d:])
        product = sum(sum(row[d:]) for row in self.product_exact[c:])
        distinct = product - sum(self.first_exact[max(c, d):])
        mean_c = Fraction(first_c, self.population)
        mean_d = Fraction(first_d, self.population)
        mean_product = Fraction(product, self.population)
        return {
            'c': c,
            'd': d,
            'subsets': self.population,
            'sum_R_c': first_c,
            'sum_R_d': first_d,
            'sum_R_c_R_d': product,
            'sum_distinct_ordered': distinct,
            'mean_R_c': mean_c,
            'mean_R_d': mean_d,
            'mean_R_c_R_d': mean_product,
            'mean_distinct_ordered': Fraction(distinct, self.population),
            'covariance': mean_product - mean_c * mean_d,
        }


class PlaneChordOracle:
    def __init__(self, q):
        if q < 2 or not prime_power(q):
            raise ValueError('q must be a prime power')
        self.q = q
        self.field = Field(q)
        self.conic = tuple((1, u, self.field.mul[u][u]) for u in range(q)) + ((0, 0, 1),)
        conic_points = set(self.conic)
        self.centers = tuple(p for p in projective_plane(q) if p not in conic_points)
        self.center_index = {p: j for j, p in enumerate(self.centers)}
        self.chord_centers = {}
        center_chords = [[] for _ in self.centers]
        for i, j in combinations(range(q + 1), 2):
            line = cross(self.field, self.conic[i], self.conic[j])
            indices = tuple(k for k, p in enumerate(self.centers) if incident(self.field, line, p))
            assert line != (0, 0, 0) and len(indices) == q - 1
            self.chord_centers[i, j] = indices
            mask = (1 << i) | (1 << j)
            for k in indices:
                center_chords[k].append(mask)
        self.center_chords = tuple(map(tuple, center_chords))
        assert len(self.centers) == q * q
        for chords in self.center_chords:
            used = 0
            for edge in chords:
                assert not used & edge
                used |= edge

    def supports(self, n):
        if not 0 <= n <= self.q + 1:
            raise ValueError('n must be between zero and q + 1')
        return combinations(range(self.q + 1), n)

    def histogram(self, support):
        counts = [0] * len(self.centers)
        for pair in combinations(support, 2):
            for k in self.chord_centers[pair]:
                counts[k] += 1
        histogram = [0] * (len(support) // 2 + 1)
        for k in counts:
            histogram[k] += 1
        return histogram

    def moment_totals(self, n):
        width = n // 2 + 1
        first = [0] * width
        products = [[0] * width for _ in range(width)]
        for support in self.supports(n):
            histogram = self.histogram(support)
            for i, h_i in enumerate(histogram):
                first[i] += h_i
                for j, h_j in enumerate(histogram):
                    products[i][j] += h_i * h_j
        population = comb(self.q + 1, n)
        assert sum(first) == population * len(self.centers)
        assert sum(map(sum, products)) == population * len(self.centers) ** 2
        return MomentTotals(population, first, products)

    def joint_center_histogram(self, n, first, second):
        """Direct subset counts for exact chord counts at two specified plane points."""
        chords_a = self.center_chords[self.center_index[first]]
        chords_b = self.center_chords[self.center_index[second]]
        counts = Counter()
        for support in self.supports(n):
            subset = sum(1 << i for i in support)
            a = sum(subset & chord == chord for chord in chords_a)
            b = sum(subset & chord == chord for chord in chords_b)
            counts[a, b] += 1
        return counts


def moment_totals(q, sizes, c, d):
    """Return subset count, two incidence totals, and the ordered distinct-center total."""
    oracle = PlaneChordOracle(q)
    result = {}
    for n in sizes:
        row = oracle.moment_totals(n).threshold(c, d)
        result[n] = (row['subsets'], row['sum_R_c'], row['sum_R_d'], row['sum_distinct_ordered'])
    return result


def check_small_fields():
    fields = (2, 3, 4, 5, 7, 8, 9, 11, 13, 16)
    checks = 0
    for q in fields:
        oracle = PlaneChordOracle(q)
        for n in range(q + 2):
            table = oracle.moment_totals(n)
            two = table.threshold(1, 2)
            assert two['sum_R_c'] == table.threshold(1)['sum_R_c']
            assert two['sum_distinct_ordered'] == two['sum_R_c_R_d'] - two['sum_R_d']
            full = table.threshold(0, 1)
            assert full['sum_R_c_R_d'] == q * q * full['sum_R_d']
            zero = table.threshold(n // 2 + 1, 0)
            assert zero['sum_R_c_R_d'] == 0
            # Every chord involves two marked points and q−1 plane centers.
            assert sum(k * v for k, v in enumerate(table.first_exact)) == comb(q + 1, n) * comb(n, 2) * (q - 1)
            checks += 1
    return {'ok': True, 'fields': fields, 'checked_field_subset_size_pairs': checks}


def compare_general_solver():
    from conic_general_center_moments import moment_totals as general_totals

    thorough = (2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17)
    extra = {
        19: (3, 7, 9, 17, 20),
        23: (2, 4, 6, 7, 18, 23),
        25: (2, 3, 6, 22, 25),
        27: (2, 3, 4, 5, 24, 28),
        32: (2, 3, 4, 30, 33),
    }
    mixed = ((1, 1), (1, 2), (2, 1), (1, 3), (2, 2), (2, 3),
             (3, 2), (3, 3), (3, 4), (4, 5), (5, 5), (5, 7))
    checked = 0
    for q in (*thorough, *extra):
        sizes = extra[q] if q in extra else range(q + 2)
        thresholds = mixed if q in extra else product(range(1, (q + 1) // 2 + 2), repeat=2)
        oracle = PlaneChordOracle(q)
        reference = {n: oracle.moment_totals(n) for n in sizes}
        for c, d in thresholds:
            actual = general_totals(q, sizes, c, d)
            for n, totals in reference.items():
                row = totals.threshold(c, d)
                expected = row['subsets'], row['sum_R_c'], row['sum_R_d'], row['sum_distinct_ordered']
                assert actual[n] == expected, (q, n, c, d, actual[n], expected)
                checked += 1
    return {'ok': True, 'thorough_fields': thorough, 'additional_field_sizes': extra,
            'checked_field_size_threshold_quadruples': checked}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--field', type=int)
    parser.add_argument('--size', type=int)
    parser.add_argument('--c', type=int, default=3)
    parser.add_argument('--d', type=int)
    parser.add_argument('--compare-general', action='store_true')
    args = parser.parse_args()
    if args.compare_general:
        result = compare_general_solver()
    elif args.field is None and args.size is None:
        result = check_small_fields()
    elif args.field is None or args.size is None:
        parser.error('--field and --size must be supplied together')
    else:
        oracle = PlaneChordOracle(args.field)
        totals = oracle.moment_totals(args.size)
        result = {
            'field': args.field,
            'size': args.size,
            'threshold': totals.threshold(args.c, args.d),
            'first_exact': totals.first_exact,
            'product_exact': totals.product_exact,
        }
    print(json.dumps(result, default=str, separators=(',', ':')))


if __name__ == '__main__':
    main()

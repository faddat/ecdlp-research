"""Characteristic-two four-positive profiles in a marked matching chart."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
import json

from max_one_existence import MATCHINGS, PAIRS, cross, dot, lines
from seven_centers_three_chart_binary import divide, mul as scalar_mul
from shared_edge_modular import Extension, Poly, Prime, prime_irreducibles


@lru_cache(maxsize=200000)
def scalar_gcd(a, b):
    while b:
        a, b = b, divide(a, b)[1]
    return a


def trim(row):
    while row and not row[-1]:
        row.pop()
    return tuple(row)


def add(a, b):
    c = list(a) + [0] * max(0, len(b) - len(a))
    for i, x in enumerate(b):
        c[i] ^= x
    return trim(c)


def scale(a, r):
    return tuple(scalar_mul(x, r) for x in a) if r else ()


def mul(a, b):
    if not a or not b:
        return ()
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] ^= scalar_mul(x, y)
    return tuple(c)


class BinaryBivariate:
    """Tuples in b with bit-vector coefficients in a."""
    zero = ()
    one = (1,)
    add = staticmethod(add)
    sub = staticmethod(add)
    mul = staticmethod(mul)


@lru_cache(maxsize=100000)
def content(a):
    common = 0
    for x in a:
        common = scalar_gcd(common, x)
    return common


@lru_cache(maxsize=100000)
def primitive(a):
    common = content(a)
    if common <= 1:
        return a
    return tuple(divide(x, common)[0] for x in a)


@lru_cache(maxsize=200000)
def gcd(a, b):
    """Primitive gcd as polynomials in b over F2(a)."""
    while b:
        if len(b) == 1:
            return (1,)
        while len(a) >= len(b):
            a = add(scale(a, b[-1]), (0,) * (len(a) - len(b)) + scale(b, a[-1]))
        a, b = b, primitive(a)
    return primitive(a)


def exact(a, b):
    c = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        i = len(a) - len(b)
        q, r = divide(a[-1], b[-1])
        assert not r
        c[i] = q
        a = add(a, (0,) * i + scale(b, q))
    assert not a
    return trim(c)


@lru_cache(maxsize=200000)
def remove_roots(a, b):
    """Saturate by b, retaining only roots off b=0 in an algebraic closure."""
    if not a:
        return ()
    while len(common := gcd(a, b)) > 1:
        a = exact(a, common)
    return a


def root_cells(sources):
    cells = []
    for f in sorted(set(sources), key=lambda x: (len(x), x)):
        updated = []
        for cell in cells:
            common = gcd(f, cell)
            if len(common) == 1:
                updated.append(cell)
                continue
            updated.append(common)
            remaining_cell = remove_roots(cell, common)
            if len(remaining_cell) > 1:
                updated.append(remaining_cell)
            f = remove_roots(f, common)
        if len(f) > 1:
            updated.append(f)
        cells = updated
    assert all(len(gcd(f, g)) == 1 for f, g in combinations(cells, 2))
    return cells


def bracket(a, b):
    return add(mul(a[0], b[1]), mul(a[1], b[0]))


def raw_chart():
    one, a, b = (1,), (2,), (0, 1)
    points = ((one, ()), ((), one), (one, one), (a, one), (b, one), (a, b))
    k = BinaryBivariate()
    line = lines(k, points)
    invalid = [bracket(a, b) for a, b in combinations(points, 2)]
    failed = [dot(k, cross(k, line[a], line[b]), line[c]) for a, b, c in MATCHINGS]
    assert failed.count(()) == 1 and all(invalid)
    forbidden = (*invalid, *(f for f in failed if f))
    raw = []
    for (a, b), partitions in PAIRS.items():
        for c, d in partitions:
            X, Y, Z = cross(k, line[c], line[d])
            for omitted, mate in ((a, b), (b, a)):
                u, v = points[mate]
                direction = add(mul(v, X), mul(u, Y)), add(mul(v, Y), mul(u, Z))
                raw.append((omitted, direction))
    return points, forbidden, raw


def generic_a():
    points, forbidden, raw = raw_chart()
    rows = []
    for i, (omitted, direction) in enumerate(raw):
        if omitted != 0:
            continue
        # A candidate equal to an old point is unusable, and its equality
        # factors can be excluded separately for each chosen pivot.
        invalid = [bracket(direction, point) for point in points]
        if not all(invalid):
            continue
        invalid.extend(forbidden)
        permanent = Counter()
        collisions = defaultdict(list)
        for j, (deleted, candidate) in enumerate(raw):
            if i == j:
                continue
            comparison = primitive(bracket(direction, candidate))
            if not comparison:
                permanent[deleted] += 1
                continue
            for f in invalid:
                comparison = remove_roots(comparison, f)
                if len(comparison) == 1:
                    break
            if len(comparison) > 1:
                collisions[comparison].append(deleted)
        cells = root_cells(collisions)
        for cell in [None, *cells]:
            counts = permanent.copy()
            counts[0] += 1
            if cell:
                for f, labels in collisions.items():
                    if len(gcd(f, cell)) > 1:
                        assert len(remove_roots(cell, f)) == 1
                        counts.update(labels)
            profile = (1, *tuple(counts[j] for j in range(6)))
            rows.append((i, cell, profile))
    return rows


def resultant(a, b):
    """Resultant in b, with arithmetic in F2[a] by Bareiss elimination."""
    m, n = len(a) - 1, len(b) - 1
    assert m > 0 and n > 0
    matrix = [[0] * i + list(reversed(a)) + [0] * (n - 1 - i) for i in range(n)]
    matrix += [[0] * i + list(reversed(b)) + [0] * (m - 1 - i) for i in range(m)]
    previous = 1
    for k in range(m + n - 1):
        pivot = next((i for i in range(k, m + n) if matrix[i][k]), None)
        assert pivot is not None
        matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
        value = matrix[k][k]
        for i in range(k + 1, m + n):
            for j in range(k + 1, m + n):
                numerator = scalar_mul(matrix[i][j], value) ^ scalar_mul(matrix[i][k], matrix[k][j])
                quotient, remainder = divide(numerator, previous)
                assert not remainder
                matrix[i][j] = quotient
        previous = value
    return matrix[-1][-1]


def to_coefficients(bits):
    return tuple((bits >> i) & 1 for i in range(bits.bit_length()))


def from_coefficients(coefficients):
    return sum(c << i for i, c in enumerate(coefficients))


def exceptional_a():
    points, forbidden, raw = raw_chart()
    polys = set()
    pairs = set()
    for omitted, direction in raw:
        if omitted != 0:
            continue
        equality = [bracket(direction, point) for point in points]
        if not all(equality):
            continue
        sources = {*forbidden, *equality, *(bracket(direction, candidate) for _, candidate in raw)}
        sources.discard(())
        polys.update(content(f) for f in sources)
        cells = root_cells(primitive(f) for f in sources)
        polys.update(f[-1] for f in cells)
        pairs.update(combinations(sorted(cells), 2))
    polys.update(resultant(f, g) for f, g in pairs)
    assert 0 not in polys
    ring = Poly(Prime(2))
    factors = {from_coefficients(h) for f in polys for h in prime_irreducibles(ring, to_coefficients(f))}
    return sorted(factors), len(pairs), max(p.bit_length() - 1 for p in polys)


def specialize_a(a_factor):
    base = Poly(Prime(2))
    field = Extension(base, to_coefficients(a_factor))
    ring = Poly(field)

    def reduce(f):
        return ring.trim(field.evaluate_a(to_coefficients(c)) for c in f)

    def reduce_pair(pt):
        return tuple(map(reduce, pt))

    def comparison(a, b):
        return ring.add(ring.mul(a[0], b[1]), ring.mul(a[1], b[0]))

    points, forbidden, raw = raw_chart()
    forbidden = [reduce(f) for f in forbidden]
    if not all(forbidden):
        return []
    old_forbidden = ring.one
    for f in forbidden:
        old_forbidden = ring.lcm(old_forbidden, ring.radical(f))
    points = tuple(map(reduce_pair, points))
    raw = [(i, reduce_pair(pt)) for i, pt in raw]
    four = []
    for i, (omitted, direction) in enumerate(raw):
        if omitted != 0:
            continue
        invalid = [comparison(direction, point) for point in points]
        if not all(invalid):
            continue
        pivot_forbidden = old_forbidden
        for f in invalid:
            pivot_forbidden = ring.lcm(pivot_forbidden, ring.radical(f))
        permanent = Counter({0: 1})
        collisions = defaultdict(list)
        for j, (deleted, candidate) in enumerate(raw):
            if i == j:
                continue
            f = ring.radical(comparison(direction, candidate))
            if not f:
                permanent[deleted] += 1
                continue
            f = ring.quotient(f, ring.gcd(f, pivot_forbidden))
            if len(f) > 1:
                collisions[f].append(deleted)
        cells = []
        for f in sorted(collisions):
            updated = []
            for cell in cells:
                common = ring.gcd(f, cell)
                if len(common) == 1:
                    updated.append(cell)
                    continue
                updated.append(common)
                if common != cell:
                    updated.append(ring.quotient(cell, common))
                f = ring.quotient(f, common)
            if len(f) > 1:
                updated.append(f)
            cells = updated
        for cell in [None, *cells]:
            counts = permanent.copy()
            if cell:
                for f, labels in collisions.items():
                    if not ring.divmod(f, cell)[1]:
                        counts.update(labels)
            if max(counts.values()) != 1 or sum(counts.values()) != 3:
                continue
            assert cell, 'A free b would require a separate finite-field count'
            b = (field.zero, field.one)
            power = b
            remain = cell
            relative_degrees = []
            for d in range(1, len(cell)):
                power = ring.powmod(power, field.size, cell)
                group = ring.gcd(remain, ring.add(power, b))
                if len(group) > 1:
                    relative_degrees.append(d)
                    remain = ring.quotient(remain, group)
            assert remain == ring.one
            four.append({
                'pivot': i,
                'b_polynomial': tuple(map(from_coefficients, cell)),
                'b_relative_degrees': relative_degrees,
                'w_homogeneous': [tuple(map(from_coefficients, coordinate)) for coordinate in direction],
                'positive_old_deletions': sorted(counts),
            })
    return four


def census():
    rows = generic_a()
    four = [row for row in rows if max(row[2]) == 1 and sum(row[2]) == 4]
    assert not four
    a_factors, pair_count, max_degree = exceptional_a()
    solutions = {a: specialize_a(a) for a in a_factors}
    degrees = {
        d * (a.bit_length() - 1)
        for a, fibers in solutions.items() for fiber in fibers for d in fiber['b_relative_degrees']
    }
    return {
        'ok': True,
        'generic_cells': len(rows),
        'generic_max_one_counts': dict(sorted(Counter(sum(r[2]) for r in rows if max(r[2]) == 1).items())),
        'a_factors': a_factors,
        'a_resultant_pair_count': pair_count,
        'max_raw_a_degree': max_degree,
        'solution_field_degrees': sorted(degrees),
        'solution_fibers': {a: fibers for a, fibers in solutions.items() if fibers},
        'encoding': 'a minimal polynomials and b coefficients in the a basis are encoded by bits, constant term first',
    }


if __name__ == '__main__':
    print(json.dumps(census(), separators=(',', ':')))

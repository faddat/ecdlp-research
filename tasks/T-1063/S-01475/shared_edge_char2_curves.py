"""Exact specializations of the four binary shared-edge curves."""

from functools import reduce
from itertools import combinations, permutations, product
from operator import xor
import json


ONE, A, D = 1, 0b10, 0b111
CURVES = ((A, D), (D, A), (ONE, D), (D, 0b100))


def mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def divide(a, b):
    q = 0
    while a and a.bit_length() >= b.bit_length():
        shift = a.bit_length() - b.bit_length()
        q ^= 1 << shift
        a ^= b << shift
    return q, a


def gcd(a, b):
    while b:
        a, b = b, divide(a, b)[1]
    return a


def irreducible_factors(x):
    assert x
    out = set()
    for degree in range(1, (x.bit_length() - 1) // 2 + 1):
        for candidate in range(1 << degree, 2 << degree):
            quotient, remainder = divide(x, candidate)
            while not remainder:
                out.add(candidate)
                x = quotient
                quotient, remainder = divide(x, candidate)
        if (x.bit_length() - 1) < 2 * degree:
            break
    if x != 1:
        out.add(x)
    return out


def matching_choices(labels):
    edges = list(combinations(labels, 2))
    return [pairs for pairs in combinations(edges, 3) if len({x for edge in pairs for x in edge}) == 6]


def cross(u, v):
    return (mul(u[1], v[2]) ^ mul(u[2], v[1]), mul(u[2], v[0]) ^ mul(u[0], v[2]),
            mul(u[0], v[1]) ^ mul(u[1], v[0]))


def dot(u, v):
    return reduce(xor, (mul(a, b) for a, b in zip(u, v)), 0)


def data_on_curve(numerator, denominator):
    points = ((1, 0), (0, 1), (A, 1), (numerator, denominator), (1, 1),
              (mul(A, numerator), denominator), (1, A))
    labels = tuple(range(7))
    excluded = set()
    chords = {}
    for i, j in combinations(labels, 2):
        u, v = points[i]
        x, y = points[j]
        bracket = mul(u, y) ^ mul(v, x)
        assert bracket
        excluded |= irreducible_factors(bracket)
        chords[i, j] = (mul(u, x), bracket, mul(v, y))
    rows = []
    for omitted in labels:
        row = []
        for pairs in matching_choices(tuple(i for i in labels if i != omitted)):
            first, second, third = (chords[pair] for pair in pairs)
            center = cross(first, second)
            row.append((pairs, center, dot(center, third)))
        assert len(row) == 15
        rows.append(row)
    return excluded, rows


def test_transversals(centers, modulus=None):
    possible_parameters = []
    collinear, tangent = 0, 0
    mod = (lambda x: divide(x, modulus)[1]) if modulus else (lambda x: x)
    for witnesses in product(*centers):
        line = tuple(mod(y) for y in cross(witnesses[0], witnesses[1]))
        assert any(line)
        equations = [mod(dot(line, center)) for center in witnesses[2:]]
        if not any(equations):
            collinear += 1
            tangent += line[1] == 0
        else:
            possible_parameters.append(reduce(gcd, equations, 0))
    return collinear, tangent, possible_parameters


def census_curve(numerator, denominator):
    excluded, rows = data_on_curve(numerator, denominator)
    generic = [[j for j, (_, _, d) in enumerate(row) if not d] for row in rows]
    determinant_exceptions = set()
    for row in rows:
        for _, _, d in row:
            if d:
                determinant_exceptions |= irreducible_factors(d)
    determinant_exceptions -= excluded

    generic_centers = [[row[j][1] for j in indices] for row, indices in zip(rows, generic)]
    collinear, tangent, collinear_candidates = test_transversals(generic_centers)
    specializations = determinant_exceptions | {q for p in collinear_candidates for q in irreducible_factors(p)}
    specializations -= excluded
    exceptions = {}
    for modulus in sorted(specializations):
        hits = [[j for j, (_, _, d) in enumerate(row) if divide(d, modulus)[1] == 0] for row in rows]
        centers = [[row[j][1] for j in indices] for row, indices in zip(rows, hits)]
        special_collinear, special_tangent, _ = test_transversals(centers, modulus)
        exceptions[modulus] = {'profile': [len(h) for h in hits], 'total': sum(map(len, hits)),
                              'extra_indices': [[j for j in h if j not in g] for g, h in zip(generic, hits)],
                              'collinear_transversals': special_collinear,
                              'tangent_transversals': special_tangent}
    return {'numerator': numerator, 'denominator': denominator, 'excluded': sorted(excluded),
            'generic_indices': generic, 'generic_total': sum(map(len, generic)),
            'generic_collinear_transversals': collinear, 'generic_tangent_transversals': tangent,
            'exceptions': exceptions}


def binary_tangent_form():
    """Verify the explicit change of chart over F_2(s), with a=s^2."""
    def frac(n, d=1):
        assert d
        q = gcd(n, d)
        return divide(n, q)[0], divide(d, q)[0]

    def add(a, b):
        return frac(mul(a[0], b[1]) ^ mul(b[0], a[1]), mul(a[1], b[1]))

    def multiply(a, b):
        return frac(mul(a[0], b[0]), mul(a[1], b[1]))

    def quotient(a, b):
        return multiply(a, (b[1], b[0]))

    zero, one, s, ds = (0, 1), (1, 1), (A, 1), (D, 1)
    a = multiply(s, s)
    r = quotient(s, ds)
    b = multiply(r, r)
    support = (None, zero, a, b, one, multiply(a, b), quotient(one, a))
    transformed = [zero if t is None else quotient(one, add(t, r)) for t in support]
    shift = reduce(add, transformed, zero)
    shifted = [add(w, shift) for w in transformed]
    scale = shifted[6]
    normalized = {quotient(w, scale) for w in shifted}
    sp1 = add(s, one)
    basis = (one, quotient(one, multiply(s, sp1)), quotient(a, sp1))
    expected = {reduce(add, (b for b, flag in zip(basis, bits) if flag), zero)
                for bits in product(range(2), repeat=3)} - {zero}
    assert shift == (0b10101, 0b1111) and scale == (D, 0b101) and normalized == expected
    t_parameters = {quotient(add(v, one), add(u, one)) for u, v in permutations(normalized, 2)
                    if multiply(multiply(u, v), add(add(u, v), one)) == one}
    assert t_parameters == {s, sp1, quotient(one, s), quotient(one, sp1), quotient(s, sp1), quotient(sp1, s)}
    return {'tangent_point': r, 'translate': shift, 'scale': scale, 'basis': basis,
            'equivalent_t_parameters': sorted(t_parameters)}


def isolated_f16():
    """Audit the four off-curve linear fibers at a primitive fifth root."""
    modulus, infinity = 31, 16

    def mod(x):
        return divide(x, modulus)[1]

    def inverse(x):
        assert x
        return next(y for y in range(1, infinity) if mod(mul(x, y)) == 1)

    def frame(t, a, b, c):
        def bracket(x, y):
            if x == y:
                return 0
            return 1 if x == infinity or y == infinity else x ^ y

        if t == c:
            return infinity
        numerator = mod(mul(bracket(t, a), bracket(b, c)))
        denominator = mod(mul(bracket(t, c), bracket(b, a)))
        return mod(mul(numerator, inverse(denominator)))

    def framed_orbit(support):
        return {tuple(sorted(frame(t, *triple) for t in support)) for triple in permutations(support, 3)}

    def square(t):
        return infinity if t == infinity else mod(mul(t, t))

    def support(a, b):
        return tuple(sorted((infinity, 0, 1, a, b, mod(mul(a, b)), inverse(a))))

    seeds = set()
    for b in (11, 3, 7, 5):
        assert all(mod(mul(b, d) ^ n) for n, d in CURVES)
        excluded, rows = data_on_curve(b, 1)
        assert modulus not in excluded
        surviving = [[center for _, center, d in row if mod(d) == 0] for row in rows]
        assert sorted(map(len, surviving)) == [1, 1, 1, 1, 1, 1, 3]
        assert test_transversals(surviving, modulus)[:2] == (0, 0)
        a = A
        for _ in range(4):
            seeds.add(support(a, b))
            a, b = square(a), square(b)
    assert len(seeds) == 8
    remaining = set(seeds)
    classes = []
    while remaining:
        representative = min(remaining)
        orbit = framed_orbit(representative)
        framed_size = len(orbit)
        assert framed_size == 70 and len(orbit & seeds) == 4
        classes.append((representative, 210 // framed_size))
        remaining -= orbit
    assert classes == [((0, 1, 2, 3, 6, 15, 16), 3), ((0, 1, 3, 4, 7, 8, 16), 3)]
    squared = tuple(sorted(square(x) for x in classes[0][0]))
    assert squared in framed_orbit(classes[1][0])
    return {'charted_supports': len(seeds), 'representatives_and_stabilizers': classes,
            'frobenius_exchanges_orbits': True, 'centers': 9, 'collinear_transversals': 0}


def census():
    curves = [census_curve(*p) for p in CURVES]
    for curve in curves:
        assert curve['excluded'] == [2, 3, 7]
        assert (curve['generic_total'], curve['generic_collinear_transversals'],
                curve['generic_tangent_transversals']) == (9, 1, 1)
        assert {k: (e['total'], e['collinear_transversals'], e['tangent_transversals'])
                for k, e in curve['exceptions'].items()} == {
                   11: (21, 3, 2), 13: (21, 3, 2), 19: (11, 1, 1), 25: (11, 1, 1), 31: (11, 1, 1),
                }
    return {'ok': True, 'curves': curves, 'tangent_form_C1': binary_tangent_form(),
            'isolated_f16': isolated_f16()}


if __name__ == '__main__':
    print(json.dumps(census(), separators=(',', ':')))

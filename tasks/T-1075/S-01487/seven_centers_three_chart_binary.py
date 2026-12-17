"""Exact characteristic-two specialization of the three-matching six-point chart."""

from collections import Counter, defaultdict
from itertools import combinations, permutations
import json


ONE, Z, D = 1, 0b10, 0b111
OLD = ((1, 0), (0, 1), (1, 1), (0b100, D), (Z, D), (Z, 1))


def mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def divide(a, b):
    quotient = 0
    while a and a.bit_length() >= b.bit_length():
        i = a.bit_length() - b.bit_length()
        quotient ^= 1 << i
        a ^= b << i
    return quotient, a


def poly_factors(a):
    assert a
    factors = set()
    for degree in range(1, (a.bit_length() - 1) // 2 + 1):
        for b in range(1 << degree, 2 << degree):
            q, r = divide(a, b)
            while not r:
                factors.add(b)
                a = q
                q, r = divide(a, b)
        if a.bit_length() - 1 < 2 * degree:
            break
    if a != 1:
        factors.add(a)
    return factors


def bracket(a, b):
    return mul(a[0], b[1]) ^ mul(a[1], b[0])


def cross(u, v):
    return (mul(u[1], v[2]) ^ mul(u[2], v[1]), mul(u[2], v[0]) ^ mul(u[0], v[2]),
            mul(u[0], v[1]) ^ mul(u[1], v[0]))


def dot(u, v):
    return mul(u[0], v[0]) ^ mul(u[1], v[1]) ^ mul(u[2], v[2])


def chord(a, b):
    return mul(a[1], b[1]), bracket(a, b), mul(a[0], b[0])


def partner(center, point):
    x, y, z = center
    u, v = point
    return mul(v, x) ^ mul(u, y), mul(v, y) ^ mul(u, z)


def matchings(labels):
    if not labels:
        yield ()
        return
    x, *rest = labels
    for i, y in enumerate(rest):
        for tail in matchings(rest[:i] + rest[i + 1:]):
            yield ((x, y), *tail)


def raw_chart():
    forbidden = set()
    for a, b in combinations(OLD, 2):
        forbidden.update(poly_factors(bracket(a, b)))
    matches = []
    for matching in matchings(range(6)):
        a, b, c = (chord(OLD[i], OLD[j]) for i, j in matching)
        determinant = dot(cross(a, b), c)
        if determinant:
            assert poly_factors(determinant) <= forbidden
        else:
            matches.append(matching)
    assert len(matches) == 3

    raw = []
    for omitted in range(6):
        for mate in range(6):
            if omitted == mate:
                continue
            complement = [i for i in range(6) if i not in (omitted, mate)]
            for first, second in matchings(complement):
                center = cross(chord(*(OLD[i] for i in first)), chord(*(OLD[i] for i in second)))
                point = partner(center, OLD[mate])
                assert any(point)
                raw.append((omitted, point))
    assert len(raw) == 90
    return forbidden, matches, raw


def collision_rows(raw, forbidden):
    points = (*OLD, *(value for _, value in raw))
    generic = []
    special = defaultdict(list)
    for i, j in combinations(range(len(points)), 2):
        comparison = bracket(points[i], points[j])
        if not comparison:
            generic.append((i, j))
        else:
            for factor in poly_factors(comparison) - forbidden:
                special[factor].append((i, j))
    return generic, special


def extension_profiles(raw, collisions):
    component = list(range(6 + len(raw)))

    def find(i):
        while component[i] != i:
            component[i] = component[component[i]]
            i = component[i]
        return i

    for i, j in collisions:
        component[find(i)] = find(j)
    forbidden = {find(i) for i in range(6)}
    classes = defaultdict(list)
    for i, (omitted, point) in enumerate(raw):
        if find(i + 6) not in forbidden:
            classes[find(i + 6)].append((omitted, point))
    profiles = Counter()
    survivors = []
    for cls in classes.values():
        by_deleted = Counter(omitted for omitted, _ in cls)
        positive = tuple(sorted((3, *by_deleted.values())))
        assert all(m <= 3 for m in positive)
        profiles[positive] += 1
        if sum(positive) == 7:
            survivors.append((positive, cls[0][1]))
    return {','.join(map(str, key)): value for key, value in sorted(profiles.items())}, survivors


class GF2Power:
    def __init__(self, degree):
        self.q = 1 << degree
        self.modulus = next(p for p in range(self.q, 2 * self.q) if poly_factors(p) == {p})
        self.inverse = {x: next(y for y in range(1, self.q) if self.multiply(x, y) == 1)
                        for x in range(1, self.q)}

    def multiply(self, a, b):
        return divide(mul(a, b), self.modulus)[1]

    def evaluate(self, polynomial, t):
        out = 0
        for bit in reversed(range(polynomial.bit_length())):
            out = self.multiply(out, t) ^ ((polynomial >> bit) & 1)
        return out

    def direction(self, coordinates, t):
        n, d = (self.evaluate(x, t) for x in coordinates)
        assert n or d
        return self.multiply(n, self.inverse[d]) if d else self.q

    def bracket(self, a, b):
        if a == b:
            return 0
        return 1 if self.q in (a, b) else a ^ b

    def normalise(self, t, a, b, c):
        if t == c:
            return self.q
        n = self.multiply(self.bracket(t, a), self.bracket(b, c))
        d = self.multiply(self.bracket(t, c), self.bracket(b, a))
        return self.multiply(n, self.inverse[d])

    def framed_orbit(self, support):
        return {tuple(sorted(self.normalise(t, *frame) for t in support))
                for frame in permutations(support, 3)}

    def determinant_profile(self, support):
        def bracket3(u, v):
            m = self.multiply
            return (m(u[1], v[2]) ^ m(u[2], v[1]), m(u[2], v[0]) ^ m(u[0], v[2]),
                    m(u[0], v[1]) ^ m(u[1], v[0]))

        def line(a, b):
            if a == self.q:
                a, b = b, a
            return (a, 1, 0) if b == self.q else (self.multiply(a, b), a ^ b, 1)

        counts = []
        for omitted in support:
            count = 0
            for pairs in matchings([v for v in support if v != omitted]):
                a, b, c = (line(*pair) for pair in pairs)
                n = bracket3(a, b)
                check = self.multiply(n[0], c[0]) ^ self.multiply(n[1], c[1]) ^ self.multiply(n[2], c[2])
                count += check == 0
            counts.append(count)
        return tuple(sorted(x for x in counts if x))


def projective_orbits(result):
    by_degree = defaultdict(dict)
    for factor, survivors in result.items():
        if survivors:
            by_degree[factor.bit_length() - 1][factor] = survivors
    census = {}
    for degree, data in sorted(by_degree.items()):
        field = GF2Power(degree)
        supports = {}
        for factor, survivors in data.items():
            roots = [z for z in range(field.q) if not field.evaluate(factor, z)]
            assert len(roots) == degree
            for z in roots:
                base = tuple(field.direction(value, z) for value in OLD)
                for profile, point in survivors:
                    w = field.direction(point, z)
                    support = tuple(sorted((*base, w)))
                    assert len(set(support)) == 7
                    assert field.determinant_profile(support) == profile
                    assert supports.setdefault(support, profile) == profile
        remain = set(supports)
        orbits = []
        while remain:
            representative = min(remain)
            normalizations = field.framed_orbit(representative)
            assert representative in normalizations and 210 % len(normalizations) == 0
            shown = normalizations & remain
            assert all(supports[p] == supports[representative] for p in shown)
            orbits.append({'representative': representative, 'profile': supports[representative],
                           'geometric_stabilizer': 210 // len(normalizations),
                           'charted_support_count': len(shown)})
            remain -= normalizations
        census[degree] = {'modulus': field.modulus, 'orbits': orbits}
        if degree == 4:
            assert field.modulus == 19
            old = ((0, 1, 2, 3, 8, 11, 16), (0, 1, 2, 5, 6, 7, 16))
            frames = ((3, 10, 2), (0, 12, 2))
            assert len(orbits) == 2
            for entry, frame, expected in zip(orbits, frames, old):
                representative = entry['representative']
                assert tuple(sorted(field.normalise(t, *frame) for t in representative)) == expected
                entry['normalizing_triple_to_raw_census_representative'] = frame
                entry['raw_census_representative'] = expected
            squared = tuple(sorted(field.multiply(x, x) if x != field.q else x
                                   for x in orbits[0]['representative']))
            assert squared in field.framed_orbit(orbits[1]['representative'])
            census[degree]['frobenius_exchanges_orbits'] = True
    return census


def census():
    forbidden, old_matches, raw = raw_chart()
    generic, special = collision_rows(raw, forbidden)
    generic_profiles, generic_seven = extension_profiles(raw, generic)
    profiles = {}
    examples = {}
    for factor, extra in sorted(special.items()):
        classified, candidates = extension_profiles(raw, generic + extra)
        profiles[factor], examples[factor] = classified, candidates
    assert forbidden == {2, 3, 7}
    assert generic_profiles == {'1,3': 36, '1,1,1,1,1,1,3': 6} and not generic_seven
    assert sorted(special) == [11, 13, 19, 25, 31, 37, 41, 47, 55, 59, 61]
    assert {factor for factor, vals in examples.items() if vals} == {19, 25, 31}
    assert all(profiles[factor] == {'1,1,1,1,3': 3, '1,1,1,1,1,1,3': 2, '1,1,1,1,1,3,3': 6}
               for factor in (19, 25, 31))
    assert all(profiles[factor] == {'3,3,3,3,3,3,3': 3} for factor in (11, 13))
    assert all(profiles[factor] == {'1,3': 6, '1,1,3': 15, '1,1,1,1,1,1,3': 6}
               for factor in (37, 41, 47, 55, 59, 61))
    return {'ok': True, 'forbidden_factors': sorted(forbidden), 'old_matches': old_matches,
            'generic_profiles': generic_profiles, 'generic_seven': generic_seven,
            'exception_profiles': profiles,
            'exception_seven': {f: vals for f, vals in examples.items() if vals},
            'geometric_orbits_by_minimal_field_degree': projective_orbits(examples)}


if __name__ == '__main__':
    print(json.dumps(census(), separators=(',', ':')))

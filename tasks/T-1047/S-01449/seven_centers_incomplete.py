"""Finite certificates for seven centers with fewer than seven positive deletions."""

from collections import Counter
from itertools import combinations, permutations
import json


class Field:
    def __init__(self, p, modulus=None):
        self.p = p
        self.modulus = modulus
        if modulus is None:
            self.q = p
            self.add = [[(a + b) % p for b in range(p)] for a in range(p)]
            self.sub = [[(a - b) % p for b in range(p)] for a in range(p)]
            self.mul = [[a * b % p for b in range(p)] for a in range(p)]
        else:
            degree = len(modulus) - 1
            self.q = p ** degree
            coefficients = [[x // p ** i % p for i in range(degree)] for x in range(self.q)]

            def encode(v):
                return sum(x % p * p ** i for i, x in enumerate(v))

            def multiply(a, b):
                poly = [0] * (2 * degree - 1)
                for i, x in enumerate(a):
                    for j, y in enumerate(b):
                        poly[i + j] += x * y
                for i in range(len(poly) - 1, degree - 1, -1):
                    coefficient = poly[i]
                    for j in range(degree):
                        poly[i - degree + j] -= coefficient * modulus[j]
                return encode(poly[:degree])

            self.add = [[encode(x + y for x, y in zip(a, b)) for b in coefficients] for a in coefficients]
            self.sub = [[encode(x - y for x, y in zip(a, b)) for b in coefficients] for a in coefficients]
            self.mul = [[multiply(a, b) for b in coefficients] for a in coefficients]
        self.inv = [None] + [row.index(1) for row in self.mul[1:]]

    def divide(self, a, b):
        return self.mul[a][self.inv[b]]

    def cross(self, u, v):
        m, s = self.mul, self.sub
        return (s[m[u[1]][v[2]]][m[u[2]][v[1]]], s[m[u[2]][v[0]]][m[u[0]][v[2]]],
                s[m[u[0]][v[1]]][m[u[1]][v[0]]])

    def dot(self, u, v):
        a, m = self.add, self.mul
        return a[a[m[u[0]][v[0]]][m[u[1]][v[1]]]][m[u[2]][v[2]]]

    def normalize_plane(self, v):
        pivot = next(x for x in v if x)
        return tuple(self.divide(x, pivot) for x in v)

    def chord(self, a, b):
        if a == self.q:
            a, b = b, a
        if b == self.q:
            return (self.sub[0][a], 1, 0)
        return (self.mul[a][b], self.sub[0][self.add[a][b]], 1)

    def bracket(self, a, b):
        aa, ab = (0, 1) if a == self.q else (1, a)
        ba, bb = (0, 1) if b == self.q else (1, b)
        return self.sub[self.mul[aa][bb]][self.mul[ab][ba]]

    def frame(self, t, a, b, c):
        n = self.mul[self.bracket(a, t)][self.bracket(c, b)]
        d = self.mul[self.bracket(c, t)][self.bracket(a, b)]
        return self.divide(n, d) if d else self.q


def matchings(items):
    if not items:
        yield ()
        return
    head, *rest = items
    for i, partner in enumerate(rest):
        for pairs in matchings(rest[:i] + rest[i + 1:]):
            yield ((head, partner), *pairs)


MATCHINGS = tuple(matchings(range(6)))
assert len(MATCHINGS) == 15


def witnesses(field, six, chords):
    for matching in MATCHINGS:
        pairs = tuple((six[i], six[j]) for i, j in matching)
        first, second, third = (chords[pair] for pair in pairs)
        center = field.cross(first, second)
        assert any(center)
        if field.dot(center, third) == 0:
            center = field.normalize_plane(center)
            assert field.mul[center[0]][center[2]] != field.mul[center[1]][center[1]]
            yield center, pairs


def table(field, support):
    chords = {pair: field.chord(*pair) for pair in combinations(support, 2)}
    rows = {x: list(witnesses(field, tuple(y for y in support if y != x), chords)) for x in support}
    centers = [center for row in rows.values() for center, _ in row]
    assert len(centers) == len(set(centers))
    return rows


def framed_census(field):
    chords = {pair: field.chord(*pair) for pair in combinations(range(field.q + 1), 2)}
    cached = {}
    patterns = Counter()
    incomplete = []
    for tail in combinations(range(2, field.q), 4):
        support = (0, 1, *tail, field.q)
        counts = []
        total = 0
        for i in (2, 3, 4, 5, 0, 1, 6):
            six = support[:i] + support[i + 1:]
            if 2 <= i <= 5 and six in cached:
                count = cached[six]
            else:
                count = sum(1 for _ in witnesses(field, six, chords))
                if 2 <= i <= 5:
                    cached[six] = count
            total += count
            counts.append(count)
            if total > 7:
                break
        if total == 7:
            pattern = tuple(sorted(counts))
            patterns[pattern] += 1
            if not all(counts):
                incomplete.append(support)
    return patterns, incomplete


def frame_orbit(field, support):
    return {tuple(sorted(field.frame(t, *frame) for t in support)) for frame in permutations(support, 3)}


def graph_invariants(support, rows):
    def edge_order(edges):
        return tuple(sorted(tuple(sorted(edge)) for edge in edges))

    def matching_order(matchings):
        return tuple(sorted(edge_order(edges) for edges in matchings))

    labels = {x: i for i, x in enumerate(support)}
    matchings_by_deletion = [matching_order(tuple((labels[u], labels[v]) for u, v in edges)
                                            for _, edges in rows[x]) for x in support]
    edge_counts = Counter(edge for choices in matchings_by_deletion for edges in choices for edge in edges)
    histogram = Counter(edge_counts.get(edge, 0) for edge in combinations(range(7), 2))
    automorphisms = 0
    for permutation in permutations(range(7)):
        if all(matching_order(((permutation[i], permutation[j]) for i, j in edges) for edges in choices)
               == matchings_by_deletion[permutation[x]] for x, choices in enumerate(matchings_by_deletion)):
            automorphisms += 1
    return {'edge_multiplicity_histogram': dict(sorted(histogram.items())),
            'matching_structure_automorphisms': automorphisms}


if __name__ == '__main__':
    fields = [Field(7), Field(2, (1, 1, 0, 1)), Field(3, (1, 0, 1)), Field(11), Field(13),
              Field(2, (1, 1, 0, 0, 1)), Field(17), Field(19), Field(23), Field(3, (1, 2, 0, 1)), Field(31)]
    known_witnesses = {13: (0, 1, 2, 3, 7, 9, 13), 16: (0, 1, 2, 3, 8, 11, 16),
                       17: (0, 1, 2, 3, 4, 5, 17),
                       19: (0, 1, 2, 3, 4, 5, 19), 23: (0, 1, 2, 3, 7, 10, 23),
                       27: (0, 1, 2, 3, 9, 19, 27), 31: (0, 1, 2, 3, 7, 23, 31)}
    output = {'ok': True, 'framed_pattern_counts': {}, 'examples': {}}
    expected16 = {(0, 0, 1, 1, 1, 1, 3): 210, (1, 1, 1, 1, 1, 1, 1): 420}
    for f in fields:
        patterns, incomplete = framed_census(f)
        if f.q < 16:
            assert not incomplete
        if f.q == 16:
            assert patterns == expected16
            rest = set(incomplete)
            orbits = []
            while rest:
                representative = min(rest)
                orbit = frame_orbit(f, representative)
                assert orbit <= rest and 210 % len(orbit) == 0
                rest.difference_update(orbit)
                orbits.append((representative, 210 // len(orbit)))
            assert orbits == [((0, 1, 2, 3, 8, 11, 16), 2), ((0, 1, 2, 5, 6, 7, 16), 2)]
            for i, (support, _) in enumerate(orbits):
                squared = tuple(sorted(f.mul[x][x] if x != f.q else x for x in support))
                assert squared in frame_orbit(f, orbits[1 - i][0])
            output['minimal_order'] = 16
            output['minimal_projective_orbits'] = orbits
            output['minimal_semilinear_orbits'] = 1
            output['minimal_counterexamples_raw'] = len(incomplete) * 16 * (16 * 16 - 1) // 210
        output['framed_pattern_counts'][f.q] = {','.join(map(str, k)): v for k, v in sorted(patterns.items())}
        if f.q in known_witnesses:
            s = known_witnesses[f.q]
            rows = table(f, s)
            counts = [len(row) for row in rows.values()]
            assert sum(counts) == 7 and (0 in counts) == (f.q != 13)
            output['examples'][f.q] = {'support': s, 'deletion_counts': counts, 'witnesses': rows,
                                       **graph_invariants(s, rows)}
    print(json.dumps(output))

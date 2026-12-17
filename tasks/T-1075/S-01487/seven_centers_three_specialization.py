"""Finite specialization certificate for seven centers with a marked triple deletion."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import gcd
import json

from seven_centers_three_chart import (
    bracket, candidate_positions, coprime_cells, extension_profiles, old_chart, squarefree,
)
from t1022_odd_symbolic_scratch import primitive, resultant, prime_factors


@lru_cache(maxsize=1)
def raw_chart():
    points, old, failed, invalid = old_chart()
    candidates = tuple((omitted, direction) for omitted, _, _, _, direction in candidate_positions(points))
    directions = (*points, *(direction for _, direction in candidates))
    bracket_rows = tuple((i, j, bracket(a, b)) for (i, a), (j, b) in combinations(enumerate(directions), 2))
    return points, old, failed, invalid, candidates, bracket_rows


def possible_bad_primes():
    _, _, failed, invalid, _, bracket_rows = raw_chart()
    polynomials = {value for value in (*failed, *invalid, *(value for _, _, value in bracket_rows)) if value}
    primes = {p for poly in polynomials for p in prime_factors(gcd(*poly))}
    cells = coprime_cells({squarefree(poly) for poly in polynomials if len(poly) > 1})
    raw_resultants = set()
    for cell in cells:
        raw_resultants.add(abs(cell[-1]))
        derivative = tuple(i * cell[i] for i in range(1, len(cell)))
        raw_resultants.add(abs(resultant(cell, derivative)))
    for a, b in combinations(cells, 2):
        raw_resultants.add(abs(resultant(a, b)))
    assert 0 not in raw_resultants
    primes.update(p for r in raw_resultants for p in prime_factors(r))
    return sorted(primes), len(cells), max(r.bit_length() for r in raw_resultants)


class PrimePoly:
    def __init__(self, p):
        self.p = p

    def trim(self, values):
        result = [value % self.p for value in values]
        while result and not result[-1]:
            result.pop()
        return tuple(result)

    def add(self, a, b):
        return self.trim((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                         for i in range(max(len(a), len(b))))

    def mul(self, a, b):
        if not a or not b:
            return ()
        result = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                result[i + j] += x * y
        return self.trim(result)

    def scale(self, a, c):
        return self.trim(x * c for x in a)

    def sub(self, a, b):
        return self.add(a, self.scale(b, -1))

    @lru_cache(maxsize=None)
    def div(self, a, b):
        inverse = pow(b[-1], -1, self.p)
        quotient = [0] * max(0, len(a) - len(b) + 1)
        while a and len(a) >= len(b):
            i = len(a) - len(b)
            coefficient = a[-1] * inverse % self.p
            quotient[i] = coefficient
            a = self.sub(a, (0,) * i + self.scale(b, coefficient))
        return self.trim(quotient), a

    def exact(self, a, b):
        quotient, remainder = self.div(a, b)
        assert not remainder
        return quotient

    def monic(self, a):
        if not a:
            return ()
        return self.scale(a, pow(a[-1], -1, self.p))

    @lru_cache(maxsize=None)
    def gcd(self, a, b):
        while b:
            a, b = b, self.div(a, b)[1]
        return self.monic(a)

    @lru_cache(maxsize=None)
    def radical(self, a):
        if len(a) <= 1:
            return self.monic(a)
        derivative = self.trim(i * a[i] for i in range(1, len(a)))
        if not derivative:
            return self.radical(tuple(a[i] for i in range(0, len(a), self.p)))
        d = self.gcd(a, derivative)
        w = self.monic(self.exact(a, d))
        common = self.radical(d)
        return self.monic(self.mul(common, self.exact(w, self.gcd(w, common))))

    def normalize(self, direction):
        u, v = direction
        common = self.gcd(u, v)
        assert common
        u, v = self.exact(u, common), self.exact(v, common)
        scale = pow((v or u)[-1], -1, self.p)
        return self.scale(u, scale), self.scale(v, scale)

    def cells(self, polynomials):
        cells = []
        for polynomial in sorted(polynomials, key=lambda a: (len(a), a)):
            if len(polynomial) <= 1:
                continue
            remaining = polynomial
            new = []
            for old in cells:
                common = self.gcd(old, remaining)
                if len(common) == 1:
                    new.append(old)
                    continue
                new.append(common)
                if old != common:
                    new.append(self.exact(old, common))
                remaining = self.exact(remaining, common)
            if len(remaining) > 1:
                new.append(remaining)
            cells = new
        assert all(len(self.gcd(a, b)) == 1 for a, b in combinations(cells, 2))
        return cells

    def inverse_in_quotient(self, a, modulus):
        f, g = modulus, a
        c, d = (), (1,)
        while g:
            quotient, remainder = self.div(f, g)
            f, g = g, remainder
            c, d = d, self.sub(c, self.mul(quotient, d))
        assert len(f) == 1
        inverse = self.div(self.scale(c, pow(f[0], -1, self.p)), modulus)[1]
        assert self.div(self.mul(a, inverse), modulus)[1] == (1,)
        return inverse


def union_components(field, cell, groups, collisions):
    parent = list(range(len(groups)))

    def representative(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for i, j, polynomial in collisions:
        if not field.div(polynomial, cell)[1]:
            parent[representative(i)] = representative(j)
    components = defaultdict(list)
    for i, group in enumerate(groups):
        components[representative(i)].append(group)
    return components.values()


def classify_prime(p, select=None):
    points, old, failed, invalid, candidates, _ = raw_chart()
    field = PrimePoly(p)
    invalid = tuple(field.trim(a) for a in invalid)
    failed = tuple(field.trim(a) for a in failed)
    if not all(invalid) or not all(failed):
        return {'prime': p, 'all_inadmissible': True, 'generic': [], 'special': []}

    forbidden = (1,)
    for polynomial in (*invalid, *failed):
        squarefree = field.radical(polynomial)
        forbidden = field.mul(forbidden, field.exact(squarefree, field.gcd(forbidden, squarefree)))

    catalog = {}
    for i, raw in enumerate(points):
        point = field.normalize(tuple(field.trim(a) for a in raw))
        assert point not in catalog
        catalog[point] = {'point': point, 'old': [i], 'deletions': Counter()}
    for omitted, raw in candidates:
        direction = tuple(field.trim(a) for a in raw)
        common = field.radical(field.gcd(*direction))
        assert not field.div(forbidden, common)[1]
        point = field.normalize(direction)
        group = catalog.setdefault(point, {'point': point, 'old': [], 'deletions': Counter()})
        group['deletions'][omitted] += 1

    def bracket_mod(a, b):
        return field.sub(field.mul(a[0], b[1]), field.mul(a[1], b[0]))

    groups = list(catalog.values())
    _, generic = extension_profiles(([group] for group in groups), select)
    collisions = []
    for (i, a), (j, b) in combinations(enumerate(groups), 2):
        r = field.radical(bracket_mod(a['point'], b['point']))
        assert r
        r = field.exact(r, field.gcd(r, forbidden))
        if len(r) > 1:
            collisions.append((i, j, r))
    cells = field.cells({poly for _, _, poly in collisions})
    special = []
    for cell in sorted(cells, key=lambda a: (len(a), a)):
        _, candidates = extension_profiles(union_components(field, cell, groups, collisions), select)
        if not candidates:
            continue
        record = []
        for result in candidates:
            (u, v), _ = result['directions'][0]
            w = field.div(field.mul(u, field.inverse_in_quotient(v, cell)), cell)[1]
            record.append({'w': w, 'profile': result['profile']})
        special.append({'z_polynomial': cell, 'extensions': record})
    return {
        'prime': p,
        'generic': [{'w_homogeneous': r['directions'][0][0], 'profile': r['profile']} for r in generic],
        'special': special,
    }


if __name__ == '__main__':
    import sys
    bad, cells, bits = possible_bad_primes()
    if '--primes' in sys.argv:
        print(json.dumps({'exceptional_primes': bad, 'cells': cells, 'largest_resultant_bits': bits}))
    else:
        buckets = [classify_prime(p) for p in bad]
        print(json.dumps({'ok': True, 'exceptional_primes': bad, 'cells': cells, 'specializations': buckets},
                         separators=(',', ':')))

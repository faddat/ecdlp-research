"""Finite-characteristic specializations of the shared-edge six-set extension chart."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
import json

from shared_edge_six_extensions import (
    FORBIDDEN, ONE, POINTS, T, bracket, candidate_positions, collision_atoms, divide,
    poly_gcd, primitive, quotient, radical,
)


def prime_divisors(n):
    n = abs(n)
    out = set()
    candidate = 2
    while candidate * candidate <= n:
        if n % candidate == 0:
            out.add(candidate)
            while n % candidate == 0:
                n //= candidate
        candidate += 1
    if n > 1:
        out.add(n)
    return out


def determinant(matrix):
    if not matrix:
        return 1
    matrix = [row[:] for row in matrix]
    sign, previous = 1, 1
    for k in range(len(matrix) - 1):
        pivot_row = next((i for i in range(k, len(matrix)) if matrix[i][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            matrix[k], matrix[pivot_row] = matrix[pivot_row], matrix[k]
            sign *= -1
        pivot = matrix[k][k]
        for i in range(k + 1, len(matrix)):
            for j in range(k + 1, len(matrix)):
                numerator = pivot * matrix[i][j] - matrix[i][k] * matrix[k][j]
                assert numerator % previous == 0
                matrix[i][j] = numerator // previous
            matrix[i][k] = 0
        previous = pivot
    return sign * matrix[-1][-1]


def resultant(a, b):
    if len(a) == 1:
        return a[0] ** (len(b) - 1)
    if len(b) == 1:
        return b[0] ** (len(a) - 1)
    a, b = tuple(reversed(a)), tuple(reversed(b))
    n, m = len(a) - 1, len(b) - 1
    matrix = [[0] * i + list(a) + [0] * (m - 1 - i) for i in range(m)]
    matrix.extend([0] * i + list(b) + [0] * (n - 1 - i) for i in range(n))
    return determinant(matrix)


class PrimePolynomial:
    def __init__(self, p):
        self.p = p

    def reduce(self, a):
        row = [x % self.p for x in a]
        while row and not row[-1]:
            row.pop()
        return tuple(row)

    def sub(self, a, b):
        out = list(a) + [0] * max(0, len(b) - len(a))
        for i, x in enumerate(b):
            out[i] -= x
        return self.reduce(out)

    def mul(self, a, b):
        if not a or not b:
            return ()
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return self.reduce(out)

    def divide(self, a, b):
        assert b
        out = [0] * max(0, len(a) - len(b) + 1)
        inv = pow(b[-1], -1, self.p)
        while len(a) >= len(b):
            i = len(a) - len(b)
            coefficient = a[-1] * inv % self.p
            out[i] = coefficient
            a = self.sub(a, (0,) * i + tuple(coefficient * y for y in b))
        return self.reduce(out), a

    def quotient(self, a, b):
        q, r = self.divide(a, b)
        assert not r
        return q

    def monic(self, a):
        if not a:
            return ()
        inv = pow(a[-1], -1, self.p)
        return self.reduce(inv * x for x in a)

    def gcd(self, a, b):
        while b:
            a, b = b, self.divide(a, b)[1]
        return self.monic(a)

    def radical(self, a):
        if len(a) < 2:
            return self.monic(a)
        derivative = self.reduce(i * x for i, x in enumerate(a) if i)
        if not derivative:
            return self.radical(a[::self.p])
        shared = self.gcd(a, derivative)
        if shared == ONE:
            return self.monic(a)
        b, c = self.quotient(a, shared), self.radical(shared)
        return self.monic(self.mul(self.quotient(b, self.gcd(b, c)), c))

    def powmod(self, a, n, modulus):
        out = ONE
        while n:
            if n & 1:
                out = self.divide(self.mul(out, a), modulus)[1]
            a = self.divide(self.mul(a, a), modulus)[1]
            n >>= 1
        return out

    def degree_factors(self, atom):
        """Square-free products of the factors of each irreducible degree."""
        out = []
        base = T
        remain = atom
        for d in range(1, len(atom)):
            if len(remain) == 1:
                break
            base = self.powmod(base, self.p, atom)
            factors = self.gcd(self.sub(base, T), remain)
            if len(factors) > 1:
                assert (len(factors) - 1) % d == 0
                out.append((d, factors))
                remain = self.quotient(remain, factors)
        assert remain == ONE
        return out


def integer_data():
    candidates = candidate_positions(normalize=False)
    directions = (*POINTS, *(w for _, w in candidates))
    labeled_edges = defaultdict(list)
    content_primes = {2, 5}
    for i, j in combinations(range(len(directions)), 2):
        value = bracket(directions[i], directions[j])
        labeled_edges[value].append((i, j))
        content_primes.update(prime_divisors(gcd(*value)))
    atoms = collision_atoms(candidate_positions())
    for comparison in labeled_edges:
        if comparison:
            square_free = radical(comparison)
            allowed = primitive(quotient(square_free, poly_gcd(square_free, FORBIDDEN)))
            for atom in atoms:
                factor = poly_gcd(atom, allowed)
                assert factor in (ONE, atom)
                if factor == atom:
                    allowed = primitive(quotient(allowed, atom))
            assert allowed == ONE
    for a, b in combinations((*atoms, FORBIDDEN), 2):
        value = resultant(a, b)
        assert value
        content_primes.update(prime_divisors(value))
    for atom in atoms:
        value = resultant(atom, tuple(i * x for i, x in enumerate(atom) if i))
        assert value
        content_primes.update(prime_divisors(value))
    return candidates, labeled_edges, atoms, sorted(content_primes)


def reduced_atoms(ring, old_atoms):
    excluded = ring.radical(ring.reduce(FORBIDDEN))
    inputs = set()
    for atom in old_atoms:
        atom = ring.radical(ring.reduce(atom))
        assert atom
        allowed = ring.quotient(atom, ring.gcd(atom, excluded))
        if len(allowed) > 1:
            inputs.add(ring.monic(allowed))
    atoms = []
    for f in sorted(inputs):
        update = []
        for old in atoms:
            shared = ring.gcd(old, f)
            if shared == ONE:
                update.append(old)
            else:
                update.append(shared)
                if len(shared) < len(old):
                    update.append(ring.quotient(old, shared))
                f = ring.quotient(f, shared)
        if len(f) > 1:
            update.append(f)
        atoms = update
    return sorted(atoms)


def root_groups(rank, edges):
    roots = list(range(rank))

    def lookup(i):
        while roots[i] != i:
            roots[i] = roots[roots[i]]
            i = roots[i]
        return i

    for u, v in edges:
        roots[lookup(u)] = lookup(v)
    return [lookup(i) for i in range(rank)]


def profiles_for_groups(candidates, components):
    excluded = set(components[:6])
    groups = defaultdict(list)
    for i, component in enumerate(components[6:]):
        if component not in excluded:
            groups[component].append(i)
    profiles = Counter()
    witnesses = defaultdict(list)
    for group in groups.values():
        if len(group) != 5:
            continue
        deletions = Counter(candidates[i][0] for i in group)
        profile = tuple(sorted([2, *(deletions.get(i, 0) for i in range(6))]))
        profiles[profile] += 1
        witnesses[profile].append(candidates[min(group)][1])
    return profiles, witnesses


def modular_census(candidates, comparisons, atoms, p):
    ring = PrimePolynomial(p)
    mod_atoms = reduced_atoms(ring, atoms)
    equivalent = defaultdict(list)
    for comparison, edges in comparisons.items():
        equivalent[ring.monic(ring.reduce(comparison))].extend(edges)
    always = equivalent.pop((), [])
    generic = profiles_for_groups(candidates, root_groups(6 + len(candidates), always))[0]
    assert not generic, (p, generic)
    profiles_by_degree = defaultdict(Counter)
    witnesses = []
    for atom in mod_atoms:
        edges = always[:]
        for polynomial, extra in equivalent.items():
            if len(polynomial) >= len(atom) and not ring.divide(polynomial, atom)[1]:
                edges.extend(extra)
        components = root_groups(6 + len(candidates), edges)
        profiles, models = profiles_for_groups(candidates, components)
        if not profiles:
            continue
        for d, factors in ring.degree_factors(atom):
            for profile, n in profiles.items():
                profiles_by_degree[d][profile] += n * (len(factors) - 1)
            witnesses.append((d, factors, [(profile, models[profile]) for profile in sorted(models)]))
    return profiles_by_degree, witnesses


def small_field(p, d):
    """The only extension needed for an exceptional orbit is cubic over F_3."""
    ring = PrimePolynomial(p)
    q = p ** d
    modulus = (1, 2, 0, 1) if d == 3 else T
    assert d == 1 or (p, d) == (3, 3)

    def row(x):
        return ring.reduce(x // (p ** i) % p for i in range(d))

    def value(xs):
        return sum(x * p ** i for i, x in enumerate(ring.divide(ring.reduce(xs), modulus)[1]))

    def add(a, b):
        return value(ring.sub(row(a), ring.reduce(-x for x in row(b))))

    def negate(a):
        return value(ring.reduce(-x for x in row(a)))

    def multiply(a, b):
        return value(ring.mul(row(a), row(b)))

    def div(a, b):
        assert b
        return multiply(a, value(ring.powmod(row(b), q - 2, modulus)))

    def evaluate(poly, t):
        out = 0
        for coefficient in reversed(poly):
            out = add(multiply(out, t), coefficient % p)
        return out

    return q, add, negate, multiply, div, evaluate


def small_orbits(p, d, choices):
    from itertools import permutations

    q, add, neg, mul, div, evaluate = small_field(p, d)

    def bracket(u, v):
        a, b = (0, 1) if u == q else (1, u)
        c, d = (0, 1) if v == q else (1, v)
        return add(mul(a, d), neg(mul(b, c)))

    def frame(t, a, b, c):
        if t == c:
            return q
        return div(mul(bracket(a, t), bracket(c, b)), mul(bracket(c, t), bracket(a, b)))

    supports = {}
    for degree, polynomial, models in choices:
        if degree != d:
            continue
        for t in range(q):
            if evaluate(polynomial, t):
                continue
            for profile, directions in models:
                for denominator, numerator in directions:
                    w = div(evaluate(numerator, t), evaluate(denominator, t))
                    support = tuple(sorted({0, 1, neg(1), t, neg(t), w, q}))
                    assert len(support) == 7
                    assert supports.setdefault(support, profile) == profile
    remaining = set(supports)
    out = []
    while remaining:
        representative = min(remaining)
        orbit = {tuple(sorted(frame(x, *triple) for x in representative))
                 for triple in permutations(representative, 3)}
        assert representative in orbit and 210 % len(orbit) == 0
        seen_here = orbit & remaining
        assert all(supports[r] == supports[representative] for r in seen_here)
        out.append((representative, 210 // len(orbit), supports[representative]))
        remaining -= seen_here
    return out


def census():
    candidates, comparisons, atoms, primes = integer_data()
    summaries = {}
    examples = {}
    for p in primes:
        if p == 2:
            continue
        profiles, models = modular_census(candidates, comparisons, atoms, p)
        if profiles:
            summaries[p] = {d: {','.join(map(str, k)): v for k, v in sorted(table.items())}
                            for d, table in sorted(profiles.items())}
            examples[p] = models
    extras = {p: small_orbits(p, 3 if p == 3 else 1, examples[p]) for p in (3, 17, 19, 23)}
    assert extras == {
        3: [((0, 1, 2, 3, 14, 25, 27), 1, (0, 0, 0, 1, 2, 2, 2))],
        17: [((0, 1, 2, 3, 15, 16, 17), 2, (0, 0, 1, 1, 1, 2, 2))],
        19: [((0, 1, 2, 3, 17, 18, 19), 2, (0, 0, 0, 0, 2, 2, 3)),
             ((0, 1, 2, 8, 11, 18, 19), 2, (0, 0, 1, 1, 1, 2, 2))],
        23: [((0, 1, 2, 3, 21, 22, 23), 2, (0, 0, 0, 0, 2, 2, 3)),
             ((0, 1, 2, 9, 14, 22, 23), 1, (0, 0, 0, 1, 1, 2, 3))],
    }
    return {'ok': True, 'candidate_primes': primes, 'seven_charts_by_minimal_t_degree': summaries,
            'seven_chart_models': examples, 'additional_projective_orbits': extras}


if __name__ == '__main__':
    print(json.dumps(census(), separators=(',', ':')))

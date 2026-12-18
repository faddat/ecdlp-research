"""Generic centers on Laurent charts of two three-edge conic matchings."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
import json
from math import comb, factorial, gcd, lcm, prod

from seven_centers_three_specialization import PrimePoly
from t1022_odd_symbolic_scratch import add, div, mul, negative, pairings, prime_factors


PAIRINGS_OF_SIX = tuple(pairings(range(6)))
DET_ORDERS = ((0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1),
              (0, 2, 1, -1), (1, 0, 2, -1), (2, 1, 0, -1))


def run_multisets(edges_per_color):
    """Color-preserving isomorphism types of the alternating path components."""
    runs = []
    for edges in range(1, 2 * edges_per_color + 1):
        canonical = ('RB' * edges)[:edges]
        runs.append(canonical)
        if edges % 2:
            runs.append(('BR' * edges)[:edges])
    runs.sort()
    counts = [(word.count('R'), word.count('B')) for word in runs]

    def build(start, red, blue):
        if not red and not blue:
            yield ()
            return
        for i in range(start, len(runs)):
            r, b = counts[i]
            if r <= red and b <= blue:
                for tail in build(i, red - r, blue - b):
                    yield runs[i], *tail

    return tuple(build(0, edges_per_color, edges_per_color))


def core_vertices(runs, shared):
    """Points (numerator exponent, denominator exponent), with None denoting zero."""
    zero = (0,) * (len(runs) + 1)
    points = []
    marked = {'R': [], 'B': []}
    for i, word in enumerate(runs, 1):
        exponent = tuple(int(j == i) for j in range(len(zero)))
        points.append((exponent, zero))
        for color in word:
            a, *seed_exponents = exponent
            exponent = (int(color == 'B') - a, *(-u for u in seed_exponents))
            marked[color].append((len(points) - 1, len(points)))
            points.append((exponent, zero))
    if shared:
        edge = (len(points), len(points) + 1)
        points.extend(((None, zero), (zero, None)))
        for row in marked.values():
            row.append(edge)
    assert len(set(points)) == len(points)
    assert all(len(row) == 3 for row in marked.values())
    return points, tuple(tuple(row) for row in marked.values())


def product_term(a, b, coefficient):
    if a is None or b is None:
        return ()
    return ((tuple(x + y for x, y in zip(a, b)), coefficient),)


def chord(a, b):
    x, y = a
    u, v = b
    return product_term(y, v, 1), product_term(x, v, -1) + product_term(y, u, -1), product_term(x, u, 1)


def determinant(lines):
    coefficients = Counter()
    a, b, c = lines
    for i, j, k, sign in DET_ORDERS:
        for (u, r), (v, s), (w, t) in product(a[i], b[j], c[k]):
            exponent = tuple(x + y + z for x, y, z in zip(u, v, w))
            coefficients[exponent] += sign * r * s * t
    return {e: c for e, c in coefficients.items() if c}


def all_matchings(points):
    chords = {(i, j): chord(points[i], points[j]) for i, j in combinations(range(len(points)), 2)}
    for labels in combinations(range(len(points)), 6):
        for pairing in PAIRINGS_OF_SIX:
            rows = tuple((labels[i], labels[j]) for i, j in pairing)
            yield rows, determinant(tuple(chords[edge] for edge in rows))


def actual_centers(matchings):
    """Group all witnesses at a center by sharing two chord edges."""
    matchings = sorted(matchings)
    parent = list(range(len(matchings)))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    seen = {}
    for i, matching in enumerate(matchings):
        for pair in combinations(matching, 2):
            if pair in seen:
                parent[root(i)] = root(seen[pair])
            else:
                seen[pair] = i
    groups = defaultdict(list)
    for i, matching in enumerate(matchings):
        groups[root(i)].append(matching)
    answer = []
    for group in groups.values():
        edges = tuple(sorted({edge for matching in group for edge in matching}))
        assert len({i for edge in edges for i in edge}) == 2 * len(edges)
        assert set(group) == set(combinations(edges, 3))
        answer.append(edges)
    return sorted(answer)


def coefficient_system(determinant_value):
    """Group by the seed exponents and remove invertible powers of a."""
    groups = defaultdict(Counter)
    for (a, *seed), value in determinant_value.items():
        groups[tuple(seed)][a] = value
    rows = set()
    for row in groups.values():
        f = tuple(row[i] for i in range(min(row), max(row) + 1))
        rows.add(f if f[-1] > 0 else negative(f))
    return tuple(sorted(rows, key=lambda f: (len(f), f)))


def analyze_core(runs, shared, systems):
    points, marked = core_vertices(runs, shared)
    matchings_by_content = defaultdict(list)
    for matching, value in all_matchings(points):
        matchings_by_content[gcd(*value.values())].append(matching)
        if value:
            system = coefficient_system(value)
            if (1,) not in system:
                systems.add(system)
    assert sum(map(len, matchings_by_content.values())) == 15 * comb(len(points), 6)
    universal = matchings_by_content[0]
    assert all(matching in universal for matching in marked)
    characteristic_exceptions = sorted({p for c in matchings_by_content if c for p in prime_factors(c)})
    cases = {0: actual_centers(universal)}
    for p in characteristic_exceptions:
        cases[p] = actual_centers(matching for c, rows in matchings_by_content.items() if c % p == 0 for matching in rows)
    assert all(len(c) >= 2 for c in cases.values())
    return {
        'runs': runs,
        'shared_edge': shared,
        'vertices': len(points),
        'marked_matchings': marked,
        'content_counts': dict(sorted((c, len(rows)) for c, rows in matchings_by_content.items())),
        'centers': cases,
        'center_counts': {p: len(centers) for p, centers in cases.items()},
    }


def scale(f, c):
    return tuple(c * x for x in f)


def bezout_pair(first, second):
    a, b = first, second
    x, y = (1,), ()
    u, v = (), (1,)
    while b:
        q, r = div(a, b)
        a, b = b, r
        x, y = y, add(x, negative(mul(q, y)))
        u, v = v, add(u, negative(mul(q, v)))
    c = 1 / Fraction(a[-1])
    a, x, u = (scale(f, c) for f in (a, x, u))
    assert add(mul(first, x), mul(second, u)) == a
    return a, x, u


def a_specializations(systems):
    """Common roots at nonzero a can only have multiplicative order at most four."""
    permitted = (0, 1)
    for d in range(1, 5):
        permitted = mul(permitted, (-1,) + (0,) * (d - 1) + (1,))

    def radical_divides(f, allowed, divide, common):
        while len(f) > 1:
            d = common(f, allowed)
            if len(d) == 1:
                return False
            f, remainder = divide(f, d)
            assert not remainder
        return True

    from t1022_odd_symbolic_scratch import poly_gcd

    bad_primes = set()
    denominators = set()
    for system in systems:
        running = system[0]
        den = 1
        for f in system[1:]:
            running, x, y = bezout_pair(running, f)
            den = lcm(den, *(Fraction(c).denominator for c in (*running, *x, *y)))
        if len(system) == 1:
            den = abs(running[-1])
        assert radical_divides(running, permitted, div, poly_gcd), (system, running)
        denominators.add(den)
        bad_primes.update(prime_factors(den))

    for p in sorted(bad_primes):
        ring = PrimePoly(p)
        allowed = ring.trim(permitted)
        for system in systems:
            running = ()
            for f in system:
                running = ring.gcd(running, ring.trim(f))
            assert running and radical_divides(running, allowed, ring.div, ring.gcd), (p, system, running)
    return {'nontrivial_coefficient_systems': len(systems), 'bezout_denominators': sorted(denominators),
            'separately_checked_primes': sorted(bad_primes), 'possible_multiplicative_orders': [1, 2, 3, 4]}


def leading_weights(cores):
    totals = defaultdict(Counter)
    for core in cores:
        runs = core['runs']
        odd = sum(len(word) % 2 for word in runs)
        repetition = prod(factorial(k) for k in Counter(runs).values())
        weight = Fraction(1, 2 ** (odd + core['shared_edge']) * repetition)
        totals[core['center_counts'][0]][len(runs)] += weight
    return {centers: {runs: str(weight) for runs, weight in sorted(counts.items())}
            for centers, counts in sorted(totals.items())}


def census():
    systems = set()
    data = [analyze_core(runs, shared, systems) for shared in (False, True) for runs in run_multisets(3 - shared)]
    primes = sorted({p for row in data for p in row['center_counts'] if p})
    summaries = {
        shared: {p: dict(sorted(Counter(row['center_counts'].get(p, row['center_counts'][0])
                                       for row in data if row['shared_edge'] == shared).items()))
                 for p in (0, *primes)}
        for shared in (False, True)
    }
    return {'ok': True, 'generic_characteristic_key': 0, 'possible_exceptional_primes': primes,
            'number_of_cores': len(data), 'summary': summaries,
            'a_specializations': a_specializations(systems), 'leading_pair_weights': leading_weights(data),
            'cores': data}


if __name__ == '__main__':
    print(json.dumps(census(), separators=(',', ':')))

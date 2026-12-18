"""Characteristic-zero extensions of the normalized three-matching six-set."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import gcd
import json

from t1022_odd_symbolic_scratch import add, negative, mul, div, primitive, poly_gcd, exact, pairings, cross, dot


@lru_cache(maxsize=None)
def canonical_gcd(a, b):
    return poly_gcd(a, b)


def multiply_all(factors):
    result = (1,)
    for factor in factors:
        result = mul(result, factor)
    return result


def squarefree(polynomial):
    polynomial = primitive(polynomial)
    if len(polynomial) <= 1:
        return polynomial
    derivative = tuple(i * polynomial[i] for i in range(1, len(polynomial)))
    return exact(polynomial, canonical_gcd(polynomial, derivative))


def remove_forbidden(polynomial, forbidden):
    if not polynomial:
        return ()
    result = squarefree(polynomial)
    return exact(result, canonical_gcd(result, forbidden))


def bracket(a, b):
    return add(mul(a[0], b[1]), negative(mul(a[1], b[0])))


def chord(a, b):
    return (mul(a[1], b[1]), negative(add(mul(a[0], b[1]), mul(a[1], b[0]))), mul(a[0], b[0]))


def other_endpoint(center, point):
    X, Y, Z = center
    u, v = point
    return (add(mul(v, X), negative(mul(u, Y))), add(mul(v, Y), negative(mul(u, Z))))


def normalized_direction(direction):
    u, v = direction
    factor = canonical_gcd(u, v)
    u, v = exact(u, factor), exact(v, factor)
    content = gcd(*u, *v)
    if (v or u)[-1] < 0:
        content = -content
    return tuple(x // content for x in u), tuple(x // content for x in v)


def old_chart():
    one, z, z_squared, denominator = (1,), (0, 1), (0, 0, 1), (1, -1, 1)
    points = ((one, ()), ((), one), (one, one), (z_squared, denominator), (z, denominator), (z, one))
    old_matchings = []
    failed = []
    forbidden_polynomials = [bracket(a, b) for a, b in combinations(points, 2)]
    for matching in pairings(range(6)):
        first, second, third = (chord(points[i], points[j]) for i, j in matching)
        determinant = dot(cross(first, second), third)
        if determinant:
            failed.append(determinant)
        else:
            old_matchings.append(matching)
    return points, old_matchings, failed, forbidden_polynomials


def candidate_positions(points):
    labels = tuple(range(6))
    for omitted in labels:
        face = tuple(i for i in labels if i != omitted)
        for partner in face:
            remaining = tuple(i for i in face if i != partner)
            for first, second in pairings(remaining):
                center = cross(chord(*(points[i] for i in first)), chord(*(points[i] for i in second)))
                candidate = other_endpoint(center, points[partner])
                assert any(candidate)
                yield omitted, partner, first, second, candidate


def coprime_cells(polynomials):
    cells = []
    for source in sorted(polynomials, key=lambda a: (len(a), a)):
        if len(source) <= 1:
            continue
        remaining = source
        refined = []
        for current in cells:
            common = canonical_gcd(current, remaining)
            if len(common) == 1:
                refined.append(current)
                continue
            refined.append(common)
            if current != common:
                refined.append(exact(current, common))
            remaining = exact(remaining, common)
        if len(remaining) > 1:
            refined.append(remaining)
        cells = refined
    assert all(len(canonical_gcd(a, b)) == 1 for a, b in combinations(cells, 2))
    return cells


def extension_profiles(components, select=None):
    if select is None:
        select = lambda profile: sum(profile) == 4
    counts = Counter()
    seven = []
    for component in components:
        if any(group['old'] for group in component):
            continue
        deletion_counts = sum((group['deletions'] for group in component), Counter())
        profile = tuple(sorted(deletion_counts.values()))
        counts[profile] += 1
        if select(profile):
            seven.append({
                'profile': tuple(sorted((*profile, 3))),
                'directions': [(group['point'], dict(group['deletions'])) for group in component],
            })
    return counts, seven


def components_at(cell, groups, collisions):
    parent = list(range(len(groups)))

    def representative(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for i, j, polynomial in collisions:
        if not div(polynomial, cell)[1]:
            parent[representative(i)] = representative(j)
    classes = defaultdict(list)
    for i, group in enumerate(groups):
        classes[representative(i)].append(group)
    return classes.values()


def run(select=None):
    points, old_matchings, failed, invalid = old_chart()
    assert len(old_matchings) == 3
    forbidden = squarefree(multiply_all(set(map(primitive, failed + invalid))))
    catalog = {}
    for i, point in enumerate(points):
        point = normalized_direction(point)
        catalog[point] = {'point': point, 'old': [i], 'deletions': Counter()}
    candidates = list(candidate_positions(points))
    assert len(candidates) == 90
    for omitted, _, _, _, raw_point in candidates:
        assert len(remove_forbidden(canonical_gcd(*raw_point), forbidden)) <= 1
        point = normalized_direction(raw_point)
        entry = catalog.setdefault(point, {'point': point, 'old': [], 'deletions': Counter()})
        entry['deletions'][omitted] += 1

    groups = list(catalog.values())
    generic_profile, generic_seven = extension_profiles(([group] for group in groups), select)
    collisions = []
    for (i, a), (j, b) in combinations(enumerate(groups), 2):
        polynomial = remove_forbidden(bracket(a['point'], b['point']), forbidden)
        assert polynomial
        if len(polynomial) > 1:
            collisions.append((i, j, polynomial))
    cells = coprime_cells({p for _, _, p in collisions})
    special = []
    for cell in sorted(cells, key=lambda a: (len(a), a)):
        _, candidates = extension_profiles(components_at(cell, groups, collisions), select)
        if candidates:
            special.append({'z_polynomial': cell, 'extensions': candidates})
    report = {
        'ok': True,
        'old_matching_witnesses': old_matchings,
        'forbidden_z': forbidden,
        'generic_direction_count_including_old_points': len(groups),
        'generic_profile_counts_excluding_old_points': sorted(generic_profile.items()),
        'generic_exact_seven': generic_seven,
        'special_cell_count': len(cells),
        'special_exact_seven': special,
    }
    return report


if __name__ == '__main__':
    print(json.dumps(run(), separators=(',', ':')))

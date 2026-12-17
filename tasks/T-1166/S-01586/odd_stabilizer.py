"""Independent raw determinant census and projective orbit check over F_17."""

from functools import lru_cache
from itertools import combinations, product
import json

PRIME = 17
INFINITY = PRIME
POINTS = range(PRIME + 1)


def pairings(items):
    if not items:
        yield ()
        return
    head, *rest = items
    for index, partner in enumerate(rest):
        for remaining in pairings(rest[:index] + rest[index + 1 :]):
            yield ((head, partner), *remaining)


def cross(a, b):
    return (
        (a[1] * b[2] - a[2] * b[1]) % PRIME,
        (a[2] * b[0] - a[0] * b[2]) % PRIME,
        (a[0] * b[1] - a[1] * b[0]) % PRIME,
    )


def dot(a, b):
    return sum(x * y for x, y in zip(a, b)) % PRIME


def normalize(point):
    inverse = pow(next(x for x in point if x), -1, PRIME)
    return tuple(x * inverse % PRIME for x in point)


def count_centers():
    conic = [(1, t, t * t % PRIME) for t in range(PRIME)] + [(0, 0, 1)]
    chords = {pair: cross(*(conic[i] for i in pair)) for pair in combinations(POINTS, 2)}
    partitions = tuple(pairings(range(6)))
    assert len(set(partitions)) == 15

    @lru_cache(maxsize=None)
    def six_centers(labels):
        hits = []
        for pair1, pair2, pair3 in partitions:
            a, b, c = (chords[labels[i], labels[j]] for i, j in (pair1, pair2, pair3))
            intersection = cross(a, b)
            if dot(intersection, c) == 0:
                x, y, z = normalize(intersection)
                assert (x * z - y * y) % PRIME
                hits.append((x, y, z))
        assert len(set(hits)) == len(hits)
        return tuple(hits)

    noncollinear = {}
    collinear = 0
    for support in combinations(POINTS, 7):
        deletions = [six_centers(support[:i] + support[i + 1 :]) for i in range(7)]
        if any(len(centers) != 1 for centers in deletions):
            continue
        centers = tuple(choices[0] for choices in deletions)
        assert len(set(centers)) == 7
        line = cross(centers[0], centers[1])
        if any(dot(line, center) for center in centers[2:]):
            noncollinear[support] = centers
        else:
            collinear += 1
    return noncollinear, collinear


def action(matrix, point):
    a, b, c, d = matrix
    x, y = (1, 0) if point == INFINITY else (point, 1)
    numerator = (a * x + b * y) % PRIME
    denominator = (c * x + d * y) % PRIME
    return numerator * pow(denominator, -1, PRIME) % PRIME if denominator else INFINITY


def projectivities():
    for leading in range(4):
        for tail in product(range(PRIME), repeat=3 - leading):
            matrix = (0,) * leading + (1,) + tail
            a, b, c, d = matrix
            if (a * d - b * c) % PRIME:
                yield matrix


def image(matrix, support):
    return tuple(sorted(action(matrix, point) for point in support))


if __name__ == '__main__':
    noncollinear, collinear = count_centers()
    representative = (0, 1, 2, 3, 6, 9, INFINITY)
    assert noncollinear[representative] == (
        (1, 3, 15), (1, 0, 16), (1, 0, 14), (1, 9, 9), (1, 1, 2), (1, 0, 11), (1, 7, 8)
    )
    matrices = list(projectivities())
    assert len(matrices) == PRIME * (PRIME * PRIME - 1)
    orbit = {image(m, representative) for m in matrices}
    stabilizer = [m for m in matrices if image(m, representative) == representative]
    assert stabilizer == [(1, 0, 0, 1), (0, 1, 1, 0)]
    assert orbit == set(noncollinear) and len(orbit) == 2448 and collinear == 0
    fixed_by_negation = sum(image((1, 0, 0, PRIME - 1), support) == support for support in orbit)
    assert fixed_by_negation == 16
    print(json.dumps({
        "ok": True,
        "field": PRIME,
        "raw_noncollinear": len(noncollinear),
        "raw_collinear": collinear,
        "orbit_size": len(orbit),
        "stabilizer": stabilizer,
        "fixed_by_negation": fixed_by_negation,
    }))

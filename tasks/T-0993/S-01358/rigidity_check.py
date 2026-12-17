"""Verify the two conic examples and all representative counts over F_31."""

import json
from collections import Counter
from itertools import combinations, product


Q = 31
INF = Q
SIX = (INF, 1, 2, 4, 8, 16)
SEVEN = (0, 1, 13, 23, 25, 27, 28)
INV = [0] + [pow(x, -1, Q) for x in range(1, Q)]


def chord(i, j):
    a, b, c = (1, 0, 0) if i == INF else (i * i, i, 1)
    d, e, f = (1, 0, 0) if j == INF else (j * j, j, 1)
    return (b * f - c * e) % Q, (c * d - a * f) % Q, (a * e - b * d) % Q


def secant_counts(points):
    lines = [chord(i, j) for i, j in combinations(points, 2)]
    plane = [(a, b, 1) for a, b in product(range(Q), repeat=2)]
    plane.extend((a, 1, 0) for a in range(Q))
    plane.append((1, 0, 0))
    counts = Counter()
    for u, v, w in plane:
        if (u * w - v * v) % Q:
            count = sum((a * u + b * v + c * w) % Q == 0 for a, b, c in lines)
            counts[count] += 1
    return dict(sorted(counts.items()))


def table():
    rows = []
    for (i, j), (k, l) in (
        ((2, 4), (8, 16)), ((2, 8), (4, 16)), ((2, 16), (4, 8)),
    ):
        # Intersect each complementary chord with V=W=1 on the chord (infinity,1).
        row = []
        for a, b, c in (chord(i, j), chord(k, l)):
            row.append((-(b + c) * INV[a]) % Q)
        rows.append(row)
    return rows


def matrices():
    # Normalize the first nonzero entry of the first row to 1.
    for b, c, d in product(range(Q), repeat=3):
        if (d - b * c) % Q:
            yield (1, b, c, d)
    for c in range(1, Q):
        for d in range(Q):
            yield (0, 1, c, d)


def image(matrix, points):
    a, b, c, d = matrix
    mask = 0
    for x in points:
        numerator, denominator = (a, c) if x == INF else (a * x + b, (c * x + d) % Q)
        y = (numerator * INV[denominator]) % Q if denominator else INF
        mask |= 1 << y
    return mask


def count_affine_classes(finite_images, affine_group):
    remaining = set(finite_images)
    classes = 0
    while remaining:
        representative = next(iter(remaining))
        points = [x for x in range(Q) if representative & (1 << x)]
        orbit = {image(g, points) for g in affine_group}
        if len(orbit) != Q * (Q - 1) or not orbit <= remaining:
            raise ArithmeticError("Affine images do not form the expected partition")
        remaining.difference_update(orbit)
        classes += 1
    return classes


def main():
    group = list(matrices())
    identity = (1, 0, 0, 1)
    original_six = image(identity, SIX)
    original_seven = image(identity, SEVEN)
    stabilizer_six = {g for g in group if image(g, SIX) == original_six}
    expected_six = {(1, 0, 0, INV[pow(2, i, Q)]) for i in range(5)}
    images = [image(g, SEVEN) for g in group]
    projective = set(images)
    finite_images = {s for s in projective if not s & (1 << INF)}
    triple = (1 << INF) | (1 << 0) | (1 << 1)
    affine_group = [g for g in group if g[2] == 0]
    observed = {
        "group_order": len(group),
        "stabilizer_six": len(stabilizer_six),
        "six_multipliers": sorted(INV[d] for _, _, _, d in stabilizer_six),
        "six_chord_table": table(),
        "six_chord_histogram": secant_counts(SIX),
        "seven_chord_histogram": secant_counts(SEVEN),
        "stabilizer_seven": images.count(original_seven),
        "projective_images": len(projective),
        "fixed_triple_images": sum(s & triple == triple for s in projective),
        "finite_images": len(finite_images),
        "affine_classes": count_affine_classes(finite_images, affine_group),
    }
    expected = {
        "group_order": 29760,
        "stabilizer_six": 5,
        "six_multipliers": [1, 2, 4, 8, 16],
        "six_chord_table": [[29, 20], [25, 18], [17, 11]],
        "six_chord_histogram": {0: 556, 1: 360, 2: 45},
        "seven_chord_histogram": {0: 436, 1: 420, 2: 105},
        "stabilizer_seven": 1,
        "projective_images": 29760,
        "fixed_triple_images": 210,
        "finite_images": 23250,
        "affine_classes": 25,
    }
    if stabilizer_six != expected_six or observed != expected:
        raise ArithmeticError(observed)
    print(json.dumps({"ok": True, **observed}, separators=(",", ":")))


if __name__ == "__main__":
    main()

"""Generic distinct centers on marked square cores of seven or eight points."""

from collections import Counter
from itertools import combinations
import json
from math import gcd

from two_matching_generic import matchings


ZERO = {}
ONE = {(0, 0, 0): 1}
X = {(1, 0, 0): 1}
Y = {(0, 1, 0): 1}
Z = {(0, 0, 1): 1}


def add(*polynomials):
    result = Counter()
    for polynomial in polynomials:
        result.update(polynomial)
    return {exponent: value for exponent, value in result.items() if value}


def neg(polynomial):
    return {exponent: -value for exponent, value in polynomial.items()}


def mul(left, right):
    result = Counter()
    for x, a in left.items():
        for y, b in right.items():
            exponent = tuple(i + j for i, j in zip(x, y))
            result[exponent] += a * b
    return {exponent: value for exponent, value in result.items() if value}


def cross(left, right):
    return tuple(
        add(
            mul(left[(i + 1) % 3], right[(i + 2) % 3]),
            neg(mul(left[(i + 2) % 3], right[(i + 1) % 3])),
        )
        for i in range(3)
    )


def bracket(left, right):
    return add(mul(left[0], right[1]), neg(mul(left[1], right[0])))


def chord(left, right):
    u, v = left
    a, b = right
    return mul(v, b), neg(add(mul(u, b), mul(v, a))), mul(u, a)


def homogeneous(affine):
    return affine, ONE


def charts():
    odd_square = [(X, ONE), (neg(X), ONE), (ONE, X), (neg(ONE), X)]
    binary_square = list(map(homogeneous, (ZERO, ONE, X, add(ONE, X))))
    return {
        "odd_square_and_run": (0, odd_square + [(Y, ONE), (neg(Y), ONE), (ONE, Y)]),
        "odd_square_and_two_edges": (0, odd_square + [(Y, ONE), (neg(Y), ONE), (Z, ONE), (ONE, Z)]),
        "binary_square_and_run": (
            2, binary_square + list(map(homogeneous, (Y, add(Y, ONE), add(Y, X)))),
        ),
        "binary_square_and_two_edges": (
            2, binary_square + list(map(homogeneous, (Y, add(Y, ONE), Z, add(Z, X)))),
        ),
    }


def vanishes(polynomial, characteristic):
    if not characteristic:
        return not polynomial
    return all(value % characteristic == 0 for value in polynomial.values())


def analyze(characteristic, points):
    edges = {}
    for i, j in combinations(range(len(points)), 2):
        separation = gcd(*bracket(points[i], points[j]).values())
        assert separation and separation & (separation - 1) == 0
        if characteristic == 2:
            assert separation == 1
        edges[i, j] = chord(points[i], points[j])

    contents = Counter()
    groups = []
    for sextet in combinations(range(len(points)), 6):
        for matching in matchings(sextet):
            first, second, third = (edges[pair] for pair in matching)
            center = cross(first, second)
            determinant = add(*(mul(a, b) for a, b in zip(center, third)))
            content = gcd(*determinant.values())
            contents[content] += 1
            assert not content or content & (content - 1) == 0
            if not vanishes(determinant, characteristic):
                continue
            assert any(not vanishes(coord, characteristic) for coord in center)
            for other, witnesses in groups:
                difference = cross(center, other)
                if all(vanishes(coord, characteristic) for coord in difference):
                    witnesses.append(matching)
                    break
                if not characteristic:
                    separation = gcd(*(value for coord in difference for value in coord.values()))
                    assert separation and separation & (separation - 1) == 0
            else:
                groups.append((center, [matching]))
    return {
        "tested_matchings": sum(contents.values()),
        "integer_contents": dict(sorted(contents.items())),
        "center_count": len(groups),
        "witnesses_by_center": [witnesses for _, witnesses in groups],
    }


def certificate():
    results = {name: analyze(*chart) for name, chart in charts().items()}
    expected = {
        "odd_square_and_run": (3, {0: 3, 1: 86, 2: 14, 4: 2}),
        "odd_square_and_two_edges": (2, {0: 2, 1: 383, 2: 34, 4: 1}),
        "binary_square_and_run": (7, {0: 1, 1: 98, 2: 6}),
        "binary_square_and_two_edges": (2, {1: 418, 2: 2}),
    }
    for name, row in results.items():
        assert (row["center_count"], row["integer_contents"]) == expected[name]
        assert all(len(witnesses) == 1 for witnesses in row["witnesses_by_center"])
    return results


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))

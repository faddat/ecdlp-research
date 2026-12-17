"""Verify the normalization constant in the symbolic deletion proof."""

from fractions import Fraction
from itertools import combinations, permutations
from math import prod


def vandermonde(points):
    return prod(b - a for a, b in combinations(points, 2))


def quintet_function(points):
    # Pin the start at vertex 0 and keep one orientation per undirected cycle.
    cycle_sum = 0
    for path in permutations(range(1, 5)):
        if path[0] < path[-1]:
            closed = (0,) + path + (0,)
            cycle_sum += prod((points[i] - points[j])**2 for i, j in zip(closed, closed[1:]))
    return Fraction(cycle_sum, vandermonde(points))


def matching_product(points):
    # Canonical row order is the order of the smaller indices of the three pairs.
    result = 1
    for a, b, c, d, e, f in permutations(range(6)):
        if not (a < c < e and a < b and c < d and e < f):
            continue
        x, y, z, t, u, v = (points[i] for i in (a, b, c, d, e, f))
        value = (z + t - x - y) * (u * v - x * y) - (u + v - x - y) * (z * t - x * y)
        result *= value
    return result


def normalization(points):
    values = [
        (-1)**i * quintet_function(points[:i] + points[i + 1:])
        for i in range(6)
    ]
    assert sum(values) == 0
    numerator = vandermonde(points)**3 * sum(value**3 for value in values)
    return numerator / matching_product(points)


if __name__ == "__main__":
    examples = [(0, 1, 2, 3, 4, 6), (0, 1, 3, 7, 9, 12)]
    constants = [normalization(points) for points in examples]
    assert constants == [192, 192]
    print(constants[0])

"""Replay the unequal-threshold leading constants against exact finite graph counts."""

from fractions import Fraction
from math import comb, factorial

from conic_general_center_moments import joint_polynomial
from conic_mixed_moment_asymptotic import (
    boundary_path_constant,
    falling,
    mixed_leading,
    path_constant,
    square_constant,
)


def interpolate_graph(n, a, b, order, shared):
    """Leading coefficient from exact counts with a growing long cycle or K short cycles."""
    expected_degree = n - a - b + (b // order if order else 0)
    if expected_degree < 0:
        return Fraction(0)
    step = 2 * (order or 1)
    counts = []
    for copies in range(n + 2, n + 4 + expected_degree):
        if order:
            components = [('cycle', step, 0, copies)]
        else:
            components = [('cycle', 2 * copies, 0, 1)]
        if shared:
            components.append(('shared', 2, 0, 1))
        counts.append(joint_polynomial(components, n, (a, b)).get((n, a, b), 0))
    for _ in range(expected_degree):
        counts = [j - i for i, j in zip(counts, counts[1:])]
    assert len(set(counts)) == 1, (n, a, b, order, shared, counts)
    return Fraction(factorial(n) * counts[0], step ** expected_degree * factorial(expected_degree))


def run():
    cases = 0
    for a, b in ((2, 1), (3, 1), (3, 2), (4, 3), (5, 2), (5, 3), (5, 4), (6, 5)):
        for n in (2 * a, 2 * a + 1, 2 * a + 2):
            small = interpolate_graph(n, a, b, 2, False)
            split = interpolate_graph(n, a, b, 2, True)
            assert small == square_constant(2, n, a, b)
            assert (small + split) / 2 == square_constant(3, n, a, b)
            if b <= 3:
                paths = sum(interpolate_graph(n, a, b, 0, h) for h in (False, True)) / 2
                assert paths == path_constant(n, a, b)
                if b == 1:
                    assert paths == mixed_leading(2, n, a, b)[1]
                if n <= 2 * a + 1:
                    assert paths == boundary_path_constant(n, a, b)
            if b == 3:
                hexagon = Fraction(falling(n, 2 * a), 6 * 2 ** (a - b) * factorial(a - b))
                for h in (False, True):
                    assert interpolate_graph(n, a, b, 3, h) == hexagon
            assert mixed_leading(3, n, a, b) == mixed_leading(3, n, b, a)
            assert mixed_leading(2, n, a, b)[0] == max(4 - a - b, 3 - a - b + b // 2)
            cases += 1
    for a in range(2, 10):
        for b in range(1, a):
            assert mixed_leading(2, 2 * a - 1, a, b) is None
            for n in (2 * a, 2 * a + 1):
                assert path_constant(n, a, b) == boundary_path_constant(n, a, b)
            if b == 1:
                n = 2 * a + 4
                assert path_constant(n, a, b) == Fraction(comb(n, 2) * falling(n, 2 * a),
                                                           2 ** a * factorial(a))
    return {"ok": True, "finite_difference_checks": cases,
            "minimal_3_2_leading": int(mixed_leading(2, 6, 3, 2)[1]),
            "minimal_4_3_binary": int(mixed_leading(2, 8, 4, 3)[1])}


if __name__ == '__main__':
    import json
    print(json.dumps(run(), sort_keys=True))

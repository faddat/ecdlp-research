"""Exact finite conic moments from the graph of two chord involutions."""

import argparse
import json
from collections import Counter
from functools import lru_cache
from math import comb, isqrt


def prime_characteristic(q):
    if q < 2:
        raise ValueError("the field order must be a prime power")
    p = next((d for d in range(2, isqrt(q) + 1) if q % d == 0), q)
    remaining = q
    while remaining % p == 0:
        remaining //= p
    if remaining != 1:
        raise ValueError("the field order must be a prime power")
    return p


def divisors_and_totients(n):
    factors = []
    remaining = n
    p = 2
    while p * p <= remaining:
        if remaining % p == 0:
            exponent = 0
            while remaining % p == 0:
                remaining //= p
                exponent += 1
            factors.append((p, exponent))
        p += 1
    if remaining > 1:
        factors.append((remaining, 1))
    values = [(1, 1)]
    for p, exponent in factors:
        values += [
            (d * p**j, phi * (p - 1) * p**(j - 1))
            for d, phi in values
            for j in range(1, exponent + 1)
        ]
    return sorted(values)


def involution_fixed_points(q, p):
    if p == 2:
        return {1: q * q - 1}
    return {2: q * (q + 1) // 2, 0: q * (q - 1) // 2}


def graph_signature(q, order, product_fixed, red_fixed, blue_fixed):
    """Return counts of components as (kind, vertices, first_color, count).

    A path or cycle alternates, starting in color 0 (red) or 1 (blue).
    """
    components = []
    if product_fixed == 2:
        components.append(("shared", 2, 0, 1))
    if product_fixed == 1:
        components.append(("isolated", 1, 0, 1))
        red_fixed -= 1
        blue_fixed -= 1
    if order % 2:
        assert red_fixed == blue_fixed
        red_paths = red_fixed
        blue_paths = 0
    else:
        assert not red_fixed % 2 and not blue_fixed % 2
        red_paths = blue_fixed // 2
        blue_paths = red_fixed // 2
    if red_paths:
        components.append(("path", order, 0, red_paths))
    if blue_paths:
        components.append(("path", order, 1, blue_paths))
    remaining = q + 1 - product_fixed - order * (red_paths + blue_paths)
    cycles, remainder = divmod(remaining, 2 * order)
    assert cycles >= 0 and not remainder
    if cycles:
        components.append(("cycle", 2 * order, 0, cycles))
    return tuple(components)


def semisimple_fixed_types(p, torus_order, order, pairs):
    if p == 2:
        return ((1, 1, pairs),)
    if (torus_order // 2) % order == 0:
        return ((2, 2, pairs // 2), (0, 0, pairs // 2))
    return ((2, 0, pairs // 2), (0, 2, pairs // 2))


def pair_graphs(q, p):
    """Aggregate graph signatures with multiplicity of ordered distinct pairs."""
    group_size = q * (q * q - 1)
    graphs = Counter()
    for product_fixed, torus_order in ((2, q - 1), (0, q + 1)):
        for order, phi in divisors_and_totients(torus_order):
            if order == 1:
                continue
            pairs = group_size * phi // 2
            for red, blue, weight in semisimple_fixed_types(p, torus_order, order, pairs):
                signature = graph_signature(q, order, product_fixed, red, blue)
                graphs[signature] += weight
    if p == 2 and q > 2:
        signature = graph_signature(q, 2, 1, 1, 1)
        graphs[signature] += (q * q - 1) * (q - 2)
    if p != 2:
        signature = graph_signature(q, p, 1, 2, 2)
        graphs[signature] += group_size
    involutions = sum(involution_fixed_points(q, p).values())
    assert sum(graphs.values()) == involutions * (involutions - 1)
    return graphs


def multiply(left, right, limit, caps):
    result = Counter()
    for (lk, lr, lb), lc in left.items():
        for (rk, rr, rb), rc in right.items():
            if lk + rk <= limit:
                result[lk + rk, min(caps[0], lr + rr), min(caps[1], lb + rb)] += lc * rc
    return result


ONE = {(0, 0, 0): 1}
VERTEX = {(1, 0, 0): 1}


def matrix_multiply(left, right, limit, caps):
    return tuple(
        tuple(
            multiply(left[i][0], right[0][j], limit, caps)
            + multiply(left[i][1], right[1][j], limit, caps)
            for j in range(2)
        )
        for i in range(2)
    )


@lru_cache(maxsize=512)
def component_polynomial(kind, size, first_color, limit, caps,
                         start_marks=(0, 0), end_marks=(0, 0)):
    if kind == "isolated":
        return {(0, 0, 0): 1, (1, *start_marks): 1}
    if kind == "shared":
        return {(0, 0, 0): 1, (1, 0, 0): 2, (2, 1, 1): 1}
    red = ((ONE, VERTEX), (ONE, {(1, 1, 0): 1}))
    blue = ((ONE, VERTEX), (ONE, {(1, 0, 1): 1}))
    first, second = (red, blue) if first_color == 0 else (blue, red)
    edges = size if kind == "cycle" else size - 1
    pair, leftover = divmod(edges, 2)
    matrix = ((ONE, {}), ({}, ONE))
    if pair:
        power = matrix_multiply(first, second, limit, caps)
        while pair:
            if pair % 2:
                matrix = matrix_multiply(matrix, power, limit, caps)
            pair //= 2
            if pair:
                power = matrix_multiply(power, power, limit, caps)
    if leftover:
        matrix = matrix_multiply(matrix, first, limit, caps)
    if kind == "cycle":
        return Counter(matrix[0][0]) + Counter(matrix[1][1])
    start = {(1, *start_marks): 1}
    unselected = Counter(matrix[0][0]) + multiply(start, matrix[1][0], limit, caps)
    selected = Counter(matrix[0][1]) + multiply(start, matrix[1][1], limit, caps)
    if not any(end_marks):
        return unselected + selected
    end = {(0, *end_marks): 1}
    return unselected + multiply(end, selected, limit, caps)


def joint_polynomial(signature, limit, caps, *, include_binary_fixed=False):
    result = ONE
    for kind, size, color, copies in signature:
        if include_binary_fixed and kind == "path":
            assert size % 2
            start, end = ((0, 1), (1, 0)) if color == 0 else ((1, 0), (0, 1))
            power = component_polynomial(kind, size, color, limit, caps, start, end)
        elif include_binary_fixed and kind == "isolated":
            power = component_polynomial(kind, size, color, limit, caps, (1, 1))
        else:
            power = component_polynomial(kind, size, color, limit, caps)
        while copies:
            if copies % 2:
                result = multiply(result, power, limit, caps)
            copies //= 2
            if copies:
                power = multiply(power, power, limit, caps)
    return result


def fixed_one(q, n, threshold, fixed):
    chord_count = (q + 1 - fixed) // 2
    return sum(
        comb(chord_count, pairs) * comb(chord_count - pairs, n - 2 * pairs - single)
        * 2**(n - 2 * pairs - single) * comb(fixed, single)
        for pairs in range(threshold, min(chord_count, n // 2) + 1)
        for single in range(fixed + 1)
        if 0 <= n - 2 * pairs - single <= chord_count - pairs
    )


def moment_totals(q, sizes, red_threshold=3, blue_threshold=None):
    """Return (supports, red first count, blue first count, ordered joint count)."""
    if blue_threshold is None:
        blue_threshold = red_threshold
    p = prime_characteristic(q)
    sizes = tuple(sorted(set(sizes)))
    if not sizes or sizes[0] < 0 or sizes[-1] > q + 1:
        raise ValueError("support sizes must range from zero to q+1")
    if min(red_threshold, blue_threshold) < 1:
        raise ValueError("chord thresholds must be positive")
    caps = (red_threshold, blue_threshold)
    joint = Counter()
    types = involution_fixed_points(q, p)
    if sizes[-1] >= 2 * max(caps):
        for signature, multiplicity in pair_graphs(q, p).items():
            counts = joint_polynomial(signature, sizes[-1], caps)
            for n in sizes:
                joint[n] += multiplicity * counts.get((n, *caps), 0)
    totals = {}
    for n in sizes:
        red, blue = (
            sum(weight * fixed_one(q, n, t, fixed) for fixed, weight in types.items())
            for t in caps
        )
        totals[n] = comb(q + 1, n), red, blue, joint[n]
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=int)
    parser.add_argument("--size", type=int, nargs="+")
    parser.add_argument("--threshold", type=int, default=3)
    parser.add_argument("--other-threshold", type=int)
    args = parser.parse_args()
    if args.field is not None:
        values = moment_totals(args.field, args.size or [7], args.threshold, args.other_threshold)
        print(json.dumps(values, sort_keys=True))
    else:
        expected = {7: (224, 6048), 8: (756, 15120), 9: (2160, 36720),
                    17: (239904, 1684224)}
        for q, (first, ordered) in expected.items():
            assert moment_totals(q, [7])[7][1:] == (first, first, ordered)
        print(json.dumps({"ok": True, "first_q9_n7": 2160, "ordered_q9_n7": 36720}))


if __name__ == "__main__":
    main()

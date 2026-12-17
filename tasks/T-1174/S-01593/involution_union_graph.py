"""Colored matching components of pairs of projective involutions."""

import argparse
from collections import Counter
from itertools import permutations, product
import json
from math import isqrt, lcm
from typing import NamedTuple

from seven_centers_minimal import prime_factors
from t1000_centers import Field, prime_power


class Signature(NamedTuple):
    rotation_order: int
    rotation_fixed: int
    shared_edges: int
    isolates: int
    mixed_end_paths: int
    red_fixed_end_paths: int
    blue_fixed_end_paths: int
    alternating_cycles: int


def graph_prediction(q, d, rotation_fixed, red_fixed, blue_fixed):
    isolates = int(rotation_fixed == 1)
    mixed, red_ends, blue_ends = 0, 0, 0
    if d % 2:
        assert red_fixed == blue_fixed
        mixed = red_fixed - isolates
    else:
        red_ends, red_remainder = divmod(red_fixed - isolates, 2)
        blue_ends, blue_remainder = divmod(blue_fixed - isolates, 2)
        assert not (red_remainder or blue_remainder)
    path_vertices = d * (mixed + red_ends + blue_ends)
    cycles, remainder = divmod(q + 1 - rotation_fixed - path_vertices, 2 * d)
    assert not remainder and cycles >= 0
    return Signature(d, rotation_fixed, int(rotation_fixed == 2), isolates, mixed, red_ends, blue_ends, cycles)


def divisors(n):
    return sorted({x for d in range(1, isqrt(n) + 1) if n % d == 0 for x in (d, n // d)})


def totient(n):
    value = n
    for p in prime_factors(n):
        value -= value // p
    return value


def predicted_histogram(q):
    p, _ = prime_power(q)
    histogram = Counter()
    for torus_size, rotation_fixed in ((q - 1, 2), (q + 1, 0)):
        torus_count = q * (q + 1) // 2 if rotation_fixed == 2 else q * (q - 1) // 2
        for d in divisors(torus_size):
            if d == 1:
                continue
            rotations = torus_count * totient(d)
            if p == 2:
                fixed_choices = {(1, 1): torus_size}
            elif (torus_size // d) % 2 == 0:
                fixed_choices = {(0, 0): torus_size // 2, (2, 2): torus_size // 2}
            else:
                fixed_choices = {(0, 2): torus_size // 2, (2, 0): torus_size // 2}
            for (red_fixed, blue_fixed), ways in fixed_choices.items():
                signature = graph_prediction(q, d, rotation_fixed, red_fixed, blue_fixed)
                histogram[signature] += rotations * ways
    if p == 2:
        if q > 2:
            signature = graph_prediction(q, 2, 1, 1, 1)
            histogram[signature] += (q * q - 1) * (q - 2)
    else:
        signature = graph_prediction(q, p, 1, 2, 2)
        histogram[signature] += q * (q * q - 1)
    involution_count = q * q - int(p == 2)
    assert sum(histogram.values()) == involution_count * (involution_count - 1)
    return histogram


def projective_involutions(field):
    q, mul, sub = field.q, field.mul, field.sub
    points = [(1, y, z) for y, z in product(range(q), repeat=2)]
    points.extend((0, 1, z) for z in range(q))
    points.append((0, 0, 1))
    maps = []
    for x, y, z in points:
        if mul[x][z] == mul[y][y]:
            continue
        if field.p == 2 and x == z == 0:
            continue
        infinity_image = field.div(y, x) if x else q
        images = []
        for t in range(q):
            numerator, denominator = sub[mul[y][t]][z], sub[mul[x][t]][y]
            images.append(field.div(numerator, denominator) if denominator else q)
        images.append(infinity_image)
        mapping = tuple(images)
        assert all(mapping[mapping[a]] == a for a in range(q + 1))
        maps.append(mapping)
    assert len(set(maps)) == len(maps) == q * q - int(field.p == 2)
    return maps


def rotation_cycle_data(red, blue):
    order, fixed = 1, 0
    seen = set()
    for start in range(len(red)):
        if start in seen:
            continue
        position = start
        cycle_length = 0
        while position not in seen:
            seen.add(position)
            position = red[blue[position]]
            cycle_length += 1
        order = lcm(order, cycle_length)
        fixed += cycle_length == 1
    return order, fixed


def graph_components(red, blue, d):
    shared = isolates = mixed = red_ends = blue_ends = cycles = 0
    seen = set()
    for start in range(len(red)):
        if start in seen:
            continue
        seen.add(start)
        vertices = [start]
        red_degree = blue_degree = 0
        for point in vertices:
            red_degree += red[point] != point
            blue_degree += blue[point] != point
            for neighbor in (red[point], blue[point]):
                if neighbor not in seen:
                    vertices.append(neighbor)
                    seen.add(neighbor)
        size = len(vertices)
        assert red_degree % 2 == blue_degree % 2 == 0
        red_edges, blue_edges = red_degree // 2, blue_degree // 2
        if size == 1:
            assert red_edges == blue_edges == 0
            isolates += 1
        elif size == 2 and red_edges == blue_edges == 1:
            shared += 1
        elif red_edges + blue_edges == size:
            assert size == 2 * d and red_edges == blue_edges == d
            cycles += 1
        else:
            assert size == d and red_edges + blue_edges == d - 1
            if red_edges == blue_edges:
                mixed += 1
            elif red_edges < blue_edges:
                assert blue_edges - red_edges == 1
                red_ends += 1
            else:
                assert red_edges - blue_edges == 1
                blue_ends += 1
    return shared, isolates, mixed, red_ends, blue_ends, cycles


def direct_histogram(q):
    involutions = projective_involutions(Field(q))
    histogram = Counter()
    for red, blue in permutations(involutions, 2):
        d, fixed = rotation_cycle_data(red, blue)
        component_data = graph_components(red, blue, d)
        signature = Signature(d, fixed, *component_data)
        histogram[signature] += 1
    return histogram


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-q", type=int, default=19, help="check all prime powers up to this order")
    parser.add_argument("--field", type=int, help="print the component histogram at a selected order")
    args = parser.parse_args()
    if args.field is not None:
        q = args.field
        if q < 2 or not prime_power(q):
            parser.error("--field must be a prime power")
        for signature, count in sorted(predicted_histogram(q).items()):
            print(json.dumps({**signature._asdict(), "ordered_pairs": count}))
        return
    for q in range(2, args.max_q + 1):
        if prime_power(q):
            prediction = predicted_histogram(q)
            assert prediction == direct_histogram(q), q
            print(q, len(prediction), sum(prediction.values()), flush=True)


if __name__ == "__main__":
    main()

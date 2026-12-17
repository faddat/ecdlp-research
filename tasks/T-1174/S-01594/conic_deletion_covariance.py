"""Covariance of two different one-point deletions of a conic support."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from math import comb, factorial, prod

from conic_general_center_moments import (
    graph_signature, involution_fixed_points, prime_characteristic, semisimple_fixed_types,
)
from conic_moment_direct_oracle import PlaneChordOracle


def supports_for_signature(signature, r):
    """Count odd supports with different missing vertices in the two matching colors."""
    sizes = {size if kind == 'path' else size // 2
             for kind, size, _, _ in signature if kind in ('path', 'cycle')}
    assert len(sizes) == 1
    d, = sizes
    cycles = sum(copies for kind, _, _, copies in signature if kind == 'cycle')
    paths = sum(copies for kind, _, _, copies in signature if kind == 'path')
    shared = sum(copies for kind, _, _, copies in signature if kind == 'shared')
    assert shared in (0, 1)
    answer = 0
    for s in range(shared + 1):
        j, t = divmod(r - s, d)
        if not (1 <= t < d):
            continue
        if cycles:
            answer += cycles * 2 * d * comb(cycles - 1, j)
        answer += paths * max(d - 2 * t, 0) * comb(cycles, j)
    return answer


def small_totients(limit):
    totients = list(range(limit + 1))
    for divisor in range(2, limit + 1):
        if totients[divisor] == divisor:
            for multiple in range(divisor, limit + 1, divisor):
                totients[multiple] -= totients[multiple] // divisor
    return totients


def different_pair_total(q, p, r):
    """Total raw incidence using only orders up to 2r and aggregate tails."""
    group_size = q * (q * q - 1)
    totients = small_totients(2 * r)
    joint_count = 0
    for fixed, torus in ((2, q - 1), (0, q + 1)):
        remaining_totient = torus - 1
        for order, phi in enumerate(totients[2:], 2):
            if torus % order:
                continue
            remaining_totient -= phi
            pair_count = group_size * phi // 2
            for red, blue, weight in semisimple_fixed_types(p, torus, order, pair_count):
                signature = graph_signature(q, order, fixed, red, blue)
                joint_count += weight * supports_for_signature(signature, r)
        # Across each semisimple order, the mean number of paths is one.
        windows = sum(q + 1 - fixed - 2 * (r - shared) for shared in (0, 1)
                      if (not shared or fixed == 2) and r > shared)
        joint_count += group_size * remaining_totient // 2 * windows
    if p == 2 and q > 2:
        signature = graph_signature(q, 2, 1, 1, 1)
        joint_count += (q * q - 1) * (q - 2) * supports_for_signature(signature, r)
    if p > 2 * r:
        joint_count += group_size * (q - 2 * r)
    elif p != 2:
        signature = graph_signature(q, p, 1, 2, 2)
        joint_count += group_size * supports_for_signature(signature, r)
    return joint_count


def exact_moments(q, r):
    p = prime_characteristic(q)
    n = 2 * r + 1
    if not 1 <= r or n > q + 1:
        raise ValueError('require r ≥ 1 and 2r + 1 ≤ q + 1')
    numerator_mean = sum(weight * comb((q + 1 - fixed) // 2, r)
                         for fixed, weight in involution_fixed_points(q, p).items())
    mean = Fraction(numerator_mean, comb(q + 1, 2 * r))
    numerator_joint = different_pair_total(q, p, r)
    joint = Fraction(numerator_joint, comb(q + 1, n) * n * (n - 1))
    return mean, joint, joint - mean * mean


def asymptotic_leading(q, r):
    """Exponent and leading coefficient for a fixed pattern of small orders."""
    if r in (1, 2):
        return None, Fraction(0)
    p = prime_characteristic(q)
    by_cycle_count = Counter()
    for d, phi in enumerate(small_totients(r - 1)[2:], 2):
        for s in (0, 1):
            j, t = divmod(r - s, d)
            if not (j >= 1 and 1 <= t < d):
                continue
            weight = Fraction(phi, 2) * (int((q - 1) % d == 0) + int(not s and (q + 1) % d == 0))
            if not s and d == p:
                weight += 1
            by_cycle_count[j] += weight / ((2 * d) ** j * factorial(j))
    top = max((j for j, value in by_cycle_count.items() if value), default=1)
    coefficient = factorial(2 * r - 1) * by_cycle_count[top]
    if top == 1:
        coefficient += Fraction(3, 2) * factorial(2 * r - 1) - prod(range(1, 2 * r, 2)) ** 2
    return 3 - 2 * r + top, coefficient


def exact_direct(oracle, r):
    """Independent plane incidence enumeration, keeping the omitted label of each center."""
    n = 2 * r + 1
    q = oracle.q
    total = distinct = 0
    for support in oracle.supports(n):
        full = sum(1 << i for i in support)
        coverage = [0] * len(oracle.centers)
        for i, j in combinations(support, 2):
            edge = (1 << i) | (1 << j)
            for center in oracle.chord_centers[i, j]:
                coverage[center] |= edge
        deletions = Counter()
        for covered in coverage:
            omitted = full ^ covered
            if omitted and not omitted & (omitted - 1):
                deletions[omitted] += 1
        incidence = sum(deletions.values())
        total += incidence
        distinct += incidence ** 2 - sum(v * v for v in deletions.values())
    mean = Fraction(total, comb(q + 1, n) * n)
    joint = Fraction(distinct, comb(q + 1, n) * n * (n - 1))
    return mean, joint, joint - mean * mean


def verify():
    checked = 0
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16):
        oracle = PlaneChordOracle(q)
        for r in range(1, min(6, q // 2) + 1):
            assert exact_moments(q, r) == exact_direct(oracle, r), (q, r)
            checked += 1
    expected = {
        3: {0: (-2, -15), 1: (-2, -15), 2: (-2, -15)},
        4: {0: (-4, -1995), 1: (-4, -2625), 2: (-4, -2625)},
        5: {0: (-5, 11340), 1: (-5, 11340), 2: (-5, 11340)},
        6: {0: (-7, 623700), 1: (-8, -48180825), 2: (-8, -33544665)},
    }
    samples = {}
    for q in (2 ** 18, 2 ** 19, 3 ** 12, 5 ** 9):
        q_class = 0 if q & 1 else (1 if q.bit_length() % 2 == 0 else 2)
        samples[q] = {}
        for r, classes in expected.items():
            exponent, coefficient = asymptotic_leading(q, r)
            assert (exponent, coefficient) == classes[q_class], (q, r)
            observed = exact_moments(q, r)[2] * q ** (-exponent)
            assert abs(observed / coefficient - 1) < Fraction(1, 100), (q, r, observed)
            samples[q][r] = {'exponent': exponent, 'coefficient': int(coefficient),
                             'scaled_covariance': float(observed)}
        assert exact_moments(q, 1)[2] == exact_moments(q, 2)[2] == 0
    return {'ok': True, 'direct_field_size_checks': checked, 'large_field_samples': samples}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--field', type=int)
    parser.add_argument('--r', type=int)
    args = parser.parse_args()
    if args.field is None and args.r is None:
        data = verify()
    elif args.field is None or args.r is None:
        parser.error('--field and --r must be supplied together')
    else:
        mean, joint, covariance = exact_moments(args.field, args.r)
        exponent, coefficient = asymptotic_leading(args.field, args.r)
        data = {'field': args.field, 'r': args.r, 'mean': mean, 'joint': joint,
                'covariance': covariance, 'leading_exponent': exponent, 'leading_coefficient': coefficient}
    print(json.dumps(data, default=str, separators=(',', ':')))


if __name__ == '__main__':
    main()

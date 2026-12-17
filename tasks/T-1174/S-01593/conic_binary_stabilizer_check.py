"""Independent raw counts of stabilizer types on the binary projective line."""

import argparse
from collections import Counter, defaultdict
from math import comb, lcm, prod


def projective_order(q):
    return q * (q * q - 1)


def divisors(n):
    return [k for k in range(1, n + 1) if n % k == 0]


def gaussian(dimension, rank, base):
    if rank > dimension:
        return 0
    numerator = prod(base ** (dimension - i) - 1 for i in range(rank))
    denominator = prod(base ** (rank - i) - 1 for i in range(rank))
    return numerator // denominator


def orbit_choices(n, large_size, large_count, small_size=0):
    """Unions of large orbits with optionally one exceptional orbit."""
    sizes = [n] if small_size == 0 else [n, n - small_size]
    return sum(comb(large_count, v // large_size) for v in sizes
               if 0 <= v <= large_size * large_count and v % large_size == 0)


def scalar_degree(order):
    degree = 1
    while (2 ** degree - 1) % order:
        degree += 1
    return degree


def embed_affine(rank, multipliers, big_rank, big_multipliers):
    if big_multipliers % multipliers or rank > big_rank:
        return 0
    k = scalar_degree(multipliers)
    if rank % k or big_rank % k:
        return 0
    spaces = gaussian(big_rank // k, rank // k, 2 ** k)
    return spaces if multipliers == 1 else spaces * 2 ** (big_rank - rank)


def predicted(m, n):
    """Counts for all groups having at least two involutions."""
    q = 2 ** m
    group = projective_order(q)
    exact = {}
    projective = {}
    for degree in reversed(divisors(m)):
        if degree < 2:
            continue
        u = 2 ** degree
        order = projective_order(u)
        exceptional = u * (u - 1) if m % (2 * degree) == 0 else 0
        regular, remainder = divmod(q - u - exceptional, order)
        assert not remainder
        fixed = orbit_choices(n, order, regular, exceptional)
        incidence = (group // order) * fixed
        for larger, count in projective.items():
            if larger % degree == 0:
                incidence -= (projective_order(2 ** larger) // order) * count
        if incidence:
            projective[degree] = incidence
            exact['P', u] = incidence

    affine = {}
    for rank in range(m, 1, -1):
        u = 2 ** rank
        for scalar in reversed(divisors(u - 1)):
            if (q - 1) % scalar or n % u:
                continue
            global_subgroups = (q + 1) * embed_affine(rank, scalar, m, q - 1)
            if scalar == 1:
                fixed = comb(q // u, n // u)
            else:
                fixed = orbit_choices(n, u * scalar, (q // u - 1) // scalar, u)
            incidence = global_subgroups * fixed
            for h, count in projective.items():
                incidence -= (2 ** h + 1) * embed_affine(rank, scalar, h, 2 ** h - 1) * count
            for (h, larger_scalar), count in affine.items():
                incidence -= embed_affine(rank, scalar, h, larger_scalar) * count
            if incidence:
                affine[rank, scalar] = incidence
                exact['A', u, scalar] = incidence

    dihedral = {}
    for c in sorted(set(divisors(q - 1) + divisors(q + 1)) - {1}, reverse=True):
        split = (q - 1) % c == 0
        extra = 2 if split else 0
        regular, remainder = divmod(q + 1 - c - extra, 2 * c)
        assert not remainder
        incidence = group // (2 * c) * orbit_choices(n, 2 * c, regular, extra)
        for h, count in projective.items():
            v = 2 ** h
            if (v - 1) % c == 0 or (v + 1) % c == 0:
                incidence -= projective_order(v) // (2 * c) * count
        for larger, count in dihedral.items():
            if larger % c == 0:
                incidence -= (larger // c) * count
        if incidence:
            dihedral[c] = incidence
            exact['D', c] = incidence
    assert all(value > 0 for value in exact.values())
    return exact


def permutation_order(g):
    remaining = set(range(len(g)))
    order = 1
    while remaining:
        i = next(iter(remaining))
        cycle_length = 0
        while i in remaining:
            remaining.remove(i)
            cycle_length += 1
            i = g[i]
        order = lcm(order, cycle_length)
    return order


def exhaustive(m):
    """Act on every subset; inspect all projectivities fixing an orbit representative."""
    from conic_binary_even_supports_verify import projectivities
    from conic_moment_direct_oracle import PlaneChordOracle

    q = 2 ** m
    generators = projectivities(PlaneChordOracle(q))
    ident = tuple(range(q + 1))
    elements = {ident}
    todo = [ident]
    while todo:
        perm = todo.pop()
        for gen in generators:
            composed = tuple(gen[k] for k in perm)
            if composed not in elements:
                elements.add(composed)
                todo.append(composed)
    assert len(elements) == projective_order(q)
    elements.remove(ident)
    involutions = {g for g in elements if all(g[g[i]] == i for i in ident)}
    assert len(involutions) == q ** 2 - 1

    def apply(g, mask):
        image = 0
        while mask:
            bit = mask & -mask
            image |= 1 << g[bit.bit_length() - 1]
            mask ^= bit
        return image

    counts = defaultdict(Counter)
    covered = set()
    for start in range(1 << (q + 1)):
        n = start.bit_count()
        if start in covered:
            continue
        covered.add(start)
        todo = [start]
        orbit_size = 0
        while todo:
            mask = todo.pop()
            orbit_size += 1
            for gen in generators:
                image = apply(gen, mask)
                if image not in covered:
                    covered.add(image)
                    todo.append(image)
        stabilizer = {g for g in elements if apply(g, start) == start}
        assert orbit_size * (len(stabilizer) + 1) == len(elements) + 1
        symmetries = stabilizer & involutions
        by_fixed_point = Counter(next(i for i, j in enumerate(g) if i == j) for g in symmetries)
        if not by_fixed_point:
            order = len(stabilizer) + 1
            assert order % 2 == 1
            assert order == 1 or any(permutation_order(g) == order for g in stabilizer)
            kind = ('cyclic', order, 1)
        elif len(by_fixed_point) == 1:
            u = len(symmetries) + 1
            kind = ('affine', u, (len(stabilizer) + 1) // u)
        elif max(by_fixed_point.values()) == 1:
            c = len(symmetries)
            assert len(stabilizer) + 1 == 2 * c
            assert any(permutation_order(g) == c for g in stabilizer)
            kind = ('dihedral', c, 1)
        else:
            u = len(by_fixed_point) - 1
            assert len(stabilizer) + 1 == projective_order(u)
            kind = ('subfield', u, 1)
        counts[n][kind] += orbit_size
    assert len(covered) == 2 ** (q + 1)
    for n, histogram in counts.items():
        assert sum(histogram.values()) == comb(q + 1, n)
        assert counts[q + 1 - n] == histogram
    return counts


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compare', action='store_true', help='check the full stabilizer formula')
    args = parser.parse_args()
    if args.compare:
        from conic_binary_stabilizer_distribution import stabilizer_distribution
    for m in (2, 3, 4):
        q = 2 ** m
        census = exhaustive(m)
        for n in range(2, q + 1, 2):
            regression = predicted(m, n)
            old_keys = {}
            for (kind, parameter, multiplier), count in census[n].items():
                if kind == 'affine' and parameter >= 4:
                    old_keys['A', parameter, multiplier] = count
                elif kind == 'dihedral':
                    old_keys['D', parameter] = count
                elif kind == 'subfield':
                    old_keys['P', parameter] = count
            assert regression == old_keys, (m, n, regression, old_keys)
        if args.compare:
            for n, raw in census.items():
                predicted_full = stabilizer_distribution(q, n)
                assert raw == predicted_full, (q, n, raw, predicted_full)
        print(f'q={q}: all {q+2} sizes classified, {2**(q+1)} supports')

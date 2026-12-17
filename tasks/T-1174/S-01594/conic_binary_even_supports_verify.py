"""Direct projective-plane verification of binary eight- and ten-point supports."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json
from math import comb

from conic_moment_direct_oracle import PlaneChordOracle


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def partner_table(edges, size):
    partners = [-1] * size
    for edge in edges:
        a, b = vertices(edge)
        assert partners[a] == partners[b] == -1
        partners[a], partners[b] = b, a
    return tuple(partners)


def full_components(red, blue):
    """Connected components closed under both partners, derived only from chord masks."""
    seen = 0
    for i in range(len(red)):
        if seen & (1 << i):
            continue
        stack = [i]
        component = 0
        closed = True
        while stack:
            v = stack.pop()
            bit = 1 << v
            if seen & bit:
                continue
            seen |= bit
            component |= bit
            for w in (red[v], blue[v]):
                if w == -1:
                    closed = False
                elif not seen & (1 << w):
                    stack.append(w)
        if closed:
            yield component


def unions_by_sizes(components, sizes):
    limit = max(sizes)
    choices = {0: {0}}
    for component in components:
        size = component.bit_count()
        add = {n + size: {support | component for support in supports}
               for n, supports in choices.items() if n + size <= limit}
        for n, supports in add.items():
            choices.setdefault(n, set()).update(supports)
    return {n: choices.get(n, set()) for n in sizes}


def multiplicative_generator(field):
    for candidate in range(1, field.q):
        seen = {1}
        value = candidate
        while value not in seen:
            seen.add(value)
            value = field.mul[value][candidate]
        if len(seen) == field.q - 1:
            return candidate
    raise AssertionError('no multiplicative generator')


def projectivities(oracle):
    q, field = oracle.q, oracle.field
    generator = multiplicative_generator(field)
    return (
        tuple(field.add[t][1] for t in range(q)) + (q,),
        tuple(field.mul[t][generator] for t in range(q)) + (q,),
        (q, *field.inv[1:], 0),
    )


def verify_transitivity(oracle, centers):
    """Check the orbit by explicit projectivities, independently of group counts."""
    permutations = projectivities(oracle)
    initial = centers[0]
    orbit = {initial}
    queue = [initial]
    while queue:
        edges = tuple(tuple(vertices(m)) for m in queue.pop())
        for action in permutations:
            new = tuple(sorted((1 << action[a]) | (1 << action[b]) for a, b in edges))
            if new not in orbit:
                orbit.add(new)
                queue.append(new)
    assert len(centers) == len(set(centers))
    assert orbit == set(centers)


def histogram_direct(oracle, r):
    return dict(sorted(Counter(oracle.histogram(support)[r] for support in oracle.supports(2 * r)).items()))


def histogram_fixed_center(oracle, sizes, *, verify_individual=False):
    q = oracle.q
    sizes = tuple(sizes)
    centers = [tuple(sorted(chords)) for chords in oracle.center_chords if chords]
    assert len(centers) == q * q - 1 and all(len(c) == q // 2 for c in centers)
    verify_transitivity(oracle, centers)
    partners = [partner_table(edges, q + 1) for edges in centers]
    multiple = defaultdict(Counter)
    for blue in partners[1:]:
        for n, supports in unions_by_sizes(full_components(partners[0], blue), sizes).items():
            multiple[n].update(supports)

    histograms = {}
    local_histograms = {}
    for n in sizes:
        # A support is generated once for each secondary center that sees it.
        # Its reference center supplies the remaining incidence.
        local = Counter(count + 1 for count in multiple[n].values())
        if verify_individual:
            for support, secondary in multiple[n].items():
                i, *others = vertices(support)
                possible = [k for j in others for k in oracle.chord_centers[i, j]]
                assert len(possible) == len(set(possible))
                count = sum(sum(support & edge == edge for edge in oracle.center_chords[k]) == n // 2
                            for k in possible)
                assert count == secondary + 1
        local_histograms[n] = dict(sorted(local.items()))
        histogram = {}
        for k, count in local.items():
            raw, remainder = divmod(count * len(centers), k)
            assert not remainder, (q, n, k, count)
            histogram[k] = raw
        incidences = sum(comb(len(edges), n // 2) for edges in oracle.center_chords)
        histogram[1] = incidences - sum(k * v for k, v in histogram.items())
        histogram[0] = comb(q + 1, n) - sum(histogram.values())
        assert histogram[0] >= 0 and histogram[1] >= 0
        histograms[n] = dict(sorted((k, v) for k, v in histogram.items() if v))
    return histograms, local_histograms


def expected_counts(q, r):
    """The proposed formula under verification, used only after the direct census."""
    m = q.bit_length() - 1
    assert q == 1 << m
    group = q * (q * q - 1)
    if r == 4:
        n7, rem7 = divmod(group * (q - 2) * (q - 4), 1344)
        n3, rem3 = divmod(group * (q - 4) * int(m % 2 == 0), 36)
        assert rem7 == rem3 == 0
        return {k: v for k, v in ((7, n7), (3, n3)) if v}
    assert r == 5
    fixed = 2 if q % 5 == 1 else 0
    n5, rem5 = divmod(group * (q - 4 - fixed) * int(m % 2 == 0), 100)
    assert not rem5
    return {5: n5} if n5 else {}


def verify_field(q, *, direct=False):
    if q < 8 or q & (q - 1):
        raise ValueError('q must be a binary field order at least 8')
    oracle = PlaneChordOracle(q)
    sizes = tuple(n for n in (8, 10) if n <= q + 1)
    histograms, local = histogram_fixed_center(oracle, sizes, verify_individual=direct)
    for n, census in histograms.items():
        if direct:
            assert census == histogram_direct(oracle, n // 2), (q, n, census)
        assert {k: v for k, v in census.items() if k >= 2} == expected_counts(q, n // 2), (q, n, census)
    return {'q': q, 'direct_subsets': direct, 'histograms_by_size': histograms,
            'fixed_center_multiple_supports_by_size': local}


def compare_odd_thresholds():
    from conic_binary_even_supports import binary_distribution

    results = []
    for q in (2, 4, 8, 16, 32, 64):
        oracle = PlaneChordOracle(q)
        sizes = tuple(2 * r for r in (1, 3, 5, 7, 9) if 2 * r <= q + 1)
        histograms, local = histogram_fixed_center(oracle, sizes, verify_individual=q <= 16)
        for n in sizes:
            if q <= 16:
                assert histograms[n] == histogram_direct(oracle, n // 2), (q, n)
            assert histograms[n] == binary_distribution(q, n // 2), (q, n, histograms[n])
        results.append({'q': q, 'histograms_by_size': histograms,
                        'fixed_center_multiple_supports_by_size': local})
    return results


def compare_two_mod_four():
    from conic_binary_even_supports import binary_distribution

    results = []
    for q in (4, 8, 16, 32, 64):
        oracle = PlaneChordOracle(q)
        sizes = tuple(n for n in (4, 12, 20, 28) if n <= q + 1)
        histograms, local = histogram_fixed_center(oracle, sizes, verify_individual=q <= 16)
        direct_sizes = []
        for n in sizes:
            if q <= 16 or (q == 32 and n == 4):
                assert histograms[n] == histogram_direct(oracle, n // 2), (q, n)
                direct_sizes.append(n)
            assert histograms[n] == binary_distribution(q, n // 2), (q, n, histograms[n])
        results.append({'q': q, 'direct_sizes': direct_sizes, 'histograms_by_size': histograms,
                        'fixed_center_multiple_supports_by_size': local})
        if q == 16:
            results[-1]['subfield_complement'] = verify_exceptional_q16(oracle, histograms[12][15])
    return results


def verify_exceptional_q16(oracle, exceptional_count):
    q, field = oracle.q, oracle.field
    assert q == 16
    subline = {x for x in range(q) if field.mul[field.mul[x][x]][field.mul[x][x]] == x} | {q}
    initial = sum(1 << x for x in range(q + 1) if x not in subline)
    center_count = sum(sum(initial & edge == edge for edge in edges) == 6 for edges in oracle.center_chords)
    assert center_count == 15
    orbit = {initial}
    queue = [initial]
    permutations = projectivities(oracle)
    while queue:
        support = tuple(vertices(queue.pop()))
        for action in permutations:
            new = sum(1 << action[x] for x in support)
            if new not in orbit:
                orbit.add(new)
                queue.append(new)
    assert len(orbit) == exceptional_count == 68
    return {'field_modulus': field.modulus, 'subline': sorted(subline),
            'centers': center_count, 'orbit_size': len(orbit)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--field', type=int)
    parser.add_argument('--direct', action='store_true')
    parser.add_argument('--compare-odd', action='store_true')
    parser.add_argument('--compare-two-mod-four', action='store_true')
    args = parser.parse_args()
    if args.compare_odd:
        result = compare_odd_thresholds()
    elif args.compare_two_mod_four:
        result = compare_two_mod_four()
    elif args.field:
        result = [verify_field(args.field, direct=args.direct or args.field <= 16)]
    else:
        result = [verify_field(q, direct=q <= 16) for q in (8, 16, 32, 64)]
    print(json.dumps({'ok': True, 'fields': result}, separators=(',', ':')))


if __name__ == '__main__':
    main()

"""Exact counts of six-point conic subsets by number of matching centers."""

import argparse
from collections import Counter
from itertools import combinations
import json
from math import comb

from seven_centers_high_profiles import MATCHINGS
from t1000_centers import Field, prime_power


MULTIPLICITIES = (0, 1, 2, 3, 4, 6, 10)


def exact_quotient(numerator, denominator):
    quotient, remainder = divmod(numerator, denominator)
    assert remainder == 0
    return quotient


def moment_counts(q):
    p, _ = prime_power(q)
    group = q * (q * q - 1)
    eta = 1 if p == 3 else 2 if q % 3 == 1 else 0
    if p == 2:
        first = (q * q - 1) * comb(q // 2, 3)
        shared = 0
    else:
        first = q * (q + 1) // 2 * comb((q - 1) // 2, 3)
        first += q * (q - 1) // 2 * comb((q + 1) // 2, 3)
        shared = exact_quotient(group * (q - 3), 16)
    disjoint = exact_quotient(group * (q - 2 - eta), 12)
    return first, shared, disjoint


def distribution(q):
    p, _ = prime_power(q)
    group = q * (q * q - 1)
    first, shared, disjoint = moment_counts(q)
    n4 = exact_quotient(group, 12) if p not in (2, 3, 5) else 0
    n6 = exact_quotient(group, 24) if p not in (2, 5) and q % 4 == 1 else 0
    n10 = exact_quotient(group, 120) if p == 5 else 0
    n2 = shared - 3 * n4 - 3 * n6 - 15 * n10
    n3 = exact_quotient(disjoint - 3 * n4 - 12 * n6 - 30 * n10, 3)
    n1 = first - (2 * n2 + 3 * n3 + 4 * n4 + 6 * n6 + 10 * n10)
    n0 = comb(q + 1, 6) - (n1 + n2 + n3 + n4 + n6 + n10)
    counts = dict(zip(MULTIPLICITIES, (n0, n1, n2, n3, n4, n6, n10)))
    assert min(counts.values()) >= 0
    return counts


def direct_statistics(q, count_tangencies=False):
    """Evaluate every matching determinant on every six-subset independently."""
    field = Field(q)
    add, sub, mul, neg = field.add, field.sub, field.mul, field.negative
    labels = range(q + 1)
    lines = {}
    for x, y in combinations(labels, 2):
        lines[x, y] = (neg[x], 1, 0) if y == q else (mul[x][y], neg[add[x][y]], 1)
    tangents = [(mul[x][x], neg[add[x][x]], 1) for x in range(q)] + [(1, 0, 0)]

    def concurrent(first, second, third):
        a, b, c = first
        d, e, f = second
        g, h, k = third
        x = sub[mul[b][f]][mul[c][e]]
        y = sub[mul[c][d]][mul[a][f]]
        z = sub[mul[a][e]][mul[b][d]]
        return add[add[mul[x][g]][mul[y][h]]][mul[z][k]] == 0

    raw = Counter()
    pairs = Counter()
    tangency_counts = Counter()
    for vertices in combinations(labels, 6):
        good = []
        matching_chords = []
        for matching in MATCHINGS:
            chords = [lines[vertices[i], vertices[j]] for i, j in matching]
            matching_chords.append(chords)
            if concurrent(*chords):
                good.append(set(matching))
        raw[len(good)] += 1
        for first, second in combinations(good, 2):
            common = len(first & second)
            assert common in (0, 1)
            pairs[common] += 1
        if count_tangencies and len(good) >= 2:
            for matching, chords in zip(MATCHINGS, matching_chords):
                for position, (i, j) in enumerate(matching):
                    first = chords[(position + 1) % 3]
                    second = chords[(position + 2) % 3]
                    tangency_counts[len(good)] += concurrent(first, second, tangents[vertices[i]])
                    tangency_counts[len(good)] += concurrent(first, second, tangents[vertices[j]])
    assert raw.keys() <= set(MULTIPLICITIES)
    assert (sum(r * count for r, count in raw.items()), pairs[1], pairs[0]) == moment_counts(q)
    return {r: raw[r] for r in MULTIPLICITIES}, tangency_counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-q", type=int, default=19, help="check all prime powers up to this order")
    parser.add_argument("--field", type=int, help="print counts for one field without direct enumeration")
    args = parser.parse_args()
    if args.field is not None:
        if args.field < 2 or not prime_power(args.field):
            parser.error("--field must be a prime power")
        print(json.dumps({args.field: distribution(args.field)}))
        return
    counts = {}
    for q in range(2, args.max_q + 1):
        if prime_power(q):
            counts[q] = distribution(q)
            assert counts[q] == direct_statistics(q)[0], q
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    main()

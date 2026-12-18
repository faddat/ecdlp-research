"""Quadratic-time deletion-profile census using marked pairs of centers."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
import json
from math import comb

from all_positive_direct_census import deletion_counter
from conic_center_moments import KINDS, exact_counts
from conic_deletion_profiles_direct import census as direct_census, profile
from t1000_centers import Field, prime_power


MARKS = (16, 12, 4, 8, 2)


def chart_supports(field, kind):
    q, add, sub, mul, neg, inv = (
        field.q, field.add, field.sub, field.mul, field.negative, field.inv,
    )
    a_values = range(2, q)
    if kind == 0:
        if field.p == 2:
            return
        for a in a_values:
            if a == neg[1]:
                continue
            six = (q, 0, 1, neg[1], a, neg[a])
            for b in a_values:
                if b not in six:
                    yield (*six, b)
    elif kind == 1:
        for a in a_values:
            c = add[sub[mul[a][a]][a]][1]
            six = (q, 0, 1, c, a, mul[c][inv[a]])
            if len(set(six)) != 6:
                continue
            for b in a_values:
                if b not in six:
                    yield (*six, b)
    elif kind == 2:
        for a, b in product(a_values, repeat=2):
            support = (q, 0, a, b, 1, mul[a][b], inv[a])
            if len(set(support)) == 7:
                yield support
    elif kind == 3:
        for a, b in product(a_values, repeat=2):
            if a == b:
                continue
            support = (q, 0, 1, a, b, mul[a][inv[b]],
                       mul[mul[a][sub[b][1]]][inv[sub[b][a]]])
            if len(set(support)) == 7:
                yield support
    else:
        assert kind == 4
        for a, b in product(a_values, repeat=2):
            denominator = sub[sub[add[a][b]][1]][mul[b][b]]
            if denominator == 0:
                continue
            support = (q, 0, 1, a, b, mul[a][inv[b]],
                       mul[mul[b][sub[a][b]]][inv[denominator]])
            if len(set(support)) == 7:
                yield support


def pair_census(q):
    field = Field(q)
    count_deletion = deletion_counter(q)
    group_size = q * (q * q - 1)
    first, expected_pairs = exact_counts(q)

    @cache
    def sorted_profile(support):
        return tuple(sorted(profile(count_deletion, support)))

    occurrences = Counter()
    chart_sizes = {}
    for kind, (name, multiplicity) in enumerate(zip(KINDS, MARKS)):
        counted = Counter(sorted_profile(tuple(sorted(labels)))
                          for labels in chart_supports(field, kind))
        chart_sizes[name] = sum(counted.values())
        assert chart_sizes[name] * group_size == multiplicity * expected_pairs[name]
        for key, times in counted.items():
            occurrences[key] += Fraction(times * group_size, multiplicity)

    raw = {}
    for key, count in occurrences.items():
        number = count / comb(sum(key), 2)
        assert number.denominator == 1
        raw[key] = int(number)
    one = first - sum(sum(key) * count for key, count in raw.items())
    zero = comb(q + 1, 7) - one - sum(raw.values())
    assert min(zero, one) >= 0
    if zero:
        raw[(0,) * 7] = zero
    if one:
        raw[(0,) * 6 + (1,)] = one
    return dict(sorted(raw.items())), chart_sizes


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=int)
    parser.add_argument("--full", action="store_true", help="Compare the direct census through q=61")
    args = parser.parse_args(argv)
    if args.field:
        q = args.field
        if q < 7 or not prime_power(q):
            parser.error("--field must be a prime power at least 7")
        raw, chart_sizes = pair_census(q)
        by_total = Counter()
        for key, count in raw.items():
            by_total[sum(key)] += count
        return {
            "ok": True, "field": q, "chart_sizes": chart_sizes,
            "profiles": sorted(raw.items()), "totals": dict(sorted(by_total.items())),
            "moments": [sum(comb(sum(key), j) * count for key, count in raw.items())
                        for j in range(1, 6)],
        }

    fields = [q for q in range(7, 62 if args.full else 38) if prime_power(q)]
    for q in fields:
        direct = {tuple(row["profile"]): row["count"] for row in direct_census(q)["profiles"]}
        raw, _ = pair_census(q)
        assert raw == direct, q
    extended = {}
    for q in (64, 81, 101, 128, 169):
        raw, chart_sizes = pair_census(q)
        extended[q] = {
            "number_of_profiles": len(raw), "normalized_marked_pairs": sum(chart_sizes.values()),
            "third_binomial_moment_numerator": sum(
                comb(sum(key), 3) * count for key, count in raw.items()
            ),
        }
    return {"ok": True, "fields": fields, "extended": extended}


if __name__ == "__main__":
    print(json.dumps(main(), separators=(",", ":")))

"""Exhaustive determinant census for deletion profiles on a regular conic."""

import argparse
from collections import Counter
from itertools import combinations
import json
from math import comb

from all_positive_direct_census import deletion_counter
from t1000_centers import Field, prime_power


def profile(count, support):
    """Keep the original order of the seven deletions."""
    return tuple(count(support[:i] + support[i + 1:]) for i in range(7))


def census(order):
    """One representative and an exact raw count per sorted deletion profile."""
    count = deletion_counter(order)
    representatives = {}
    framed = Counter()
    for middle in combinations(range(2, order), 4):
        support = (0, 1, *middle, order)
        ordered = profile(count, support)
        key = tuple(sorted(ordered))
        framed[key] += 1
        representatives.setdefault(key, (support, ordered))

    field = Field(order)
    group_size = order * (order * order - 1)
    rows = []
    for key in sorted(framed):
        # Count a set together with one of its ordered triples. The projective
        # group carries any prescribed ordered triple to the standard frame.
        raw_count, remainder = divmod(framed[key] * group_size, 7 * 6 * 5)
        assert remainder == 0
        support, ordered = representatives[key]
        rows.append({
            "profile": key,
            "count": raw_count,
            "representative": support,
            "deletions": ordered,
        })
    assert sum(row["count"] for row in rows) == comb(order + 1, 7)
    return {"field": order, "prime": field.p, "modulus": field.modulus, "profiles": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orders", nargs="*", type=int)
    parser.add_argument("--through", type=int)
    args = parser.parse_args()
    orders = args.orders
    if args.through is not None:
        orders += [q for q in range(7, args.through + 1) if prime_power(q)]
    for order in sorted(set(orders)):
        if order < 7 or not prime_power(order):
            parser.error(f"{order} is not a supported field order")
        print(json.dumps(census(order), separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()

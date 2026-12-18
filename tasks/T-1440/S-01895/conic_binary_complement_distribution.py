"""Exact binary maximal chord-center distributions via a marked complement."""

import argparse
from collections import Counter
from itertools import combinations
import json
from math import comb

from conic_binary_even_supports import binary_distribution, group_size
from t1000_centers import Field


PAIRINGS = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))


def marked_census(q, missing):
    field = Field(q)
    a = missing // 2
    m, inv = field.mul, field.inv
    sqrt = {m[a][a]: a for a in range(q)}
    chords = {
        (a, b): ((a, 1, 0) if b == q else (m[a][b], a ^ b, 1))
        for a, b in combinations(range(q + 1), 2)
    }

    def intersection(one, two):
        x, y, z = (m[one[(i + 1) % 3]][two[(i + 2) % 3]]
                   ^ m[one[(i + 2) % 3]][two[(i + 1) % 3]] for i in range(3))
        i = inv[x or y or z]
        return m[i][x], m[i][y], m[i][z]

    def partner(label, x, y, z):
        if label == q:
            return m[y][inv[x]] if x else q
        numerator = m[label][y] ^ z
        denominator = m[label][x] ^ y
        return m[numerator][inv[denominator]] if denominator else q

    marked = Counter()
    for paired in combinations(range(2, q, 2), a - 2):
        labels = (0, 1, *(label for t in paired for label in (t, t ^ 1)), q)
        members = set(labels)
        centers = set()
        for quad in combinations(labels, 4):
            for (i, j), (k, ell) in PAIRINGS:
                centers.add(intersection(chords[quad[i], quad[j]], chords[quad[k], quad[ell]]))
        baseline = 0
        full = Counter()
        almost = Counter()
        for center in centers:
            x, _, z = center
            fixed = sqrt[m[z][inv[x]]] if x else q
            outside_partners = [p for t in labels if (p := partner(t, *center)) not in members]
            matched = (len(labels) - len(outside_partners) - int(fixed in members)) // 2
            if matched == a - 1:
                if fixed in members:
                    baseline += 1
                else:
                    (candidate,) = outside_partners
                    full[candidate] += 1
                    almost[fixed] += 1
            elif matched == a - 2 and fixed in members:
                almost.update(outside_partners)
        candidates = full.keys() | almost.keys()
        for c in candidates:
            marked[full[c], baseline + almost[c]] += 1
        outside = q - (missing - 2) - len(candidates)
        assert outside >= 0
        if outside:
            marked[0, baseline] += outside
    return marked


def complement_joint(q, missing):
    if q & (q - 1) or missing < 8 or missing % 2 or missing >= q:
        raise ValueError("require binary q and an even complement size from eight to q-2")
    marked = marked_census(q, missing)
    group = group_size(q)
    result = {}
    found = Counter()
    for (x, z), count in marked.items():
        raw, remainder = divmod(group * count, (missing - 2) * z)
        assert not remainder and z >= 1
        result[x, z] = raw
        found[x] += raw
    for x, count in binary_distribution(q, missing // 2).items():
        remaining = count - found[x]
        assert remaining >= 0
        if remaining:
            result[x, 0] = remaining
    assert sum(result.values()) == comb(q + 1, missing)
    return dict(sorted(result.items()))


def complement_distribution(q, missing):
    counts = Counter()
    for (x, z), count in complement_joint(q, missing).items():
        counts[x + z] += count
    return dict(sorted(counts.items()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=int)
    parser.add_argument("--missing", type=int, default=8)
    args = parser.parse_args()
    if args.field is not None:
        counts = complement_distribution(args.field, args.missing)
        print(json.dumps({"ok": True, "field": args.field, "missing": args.missing,
                          "raw_counts": counts}))
        return
    q16 = complement_distribution(16, 8)
    q32 = complement_distribution(32, 8)
    assert q16 == {5: 16320, 7: 510, 9: 3400, 11: 4080}
    assert q32 == {0: 3470016, 1: 6383520, 2: 2618880, 3: 1145760, 5: 81840, 7: 184140}
    assert complement_distribution(16, 10) == {5: 408, 7: 12240, 9: 2720, 11: 4080}
    assert complement_distribution(16, 12) == {15: 6188}
    assert complement_distribution(16, 14) == {45: 680}
    print(json.dumps({"ok": True, "q16_missing8": q16, "q32_missing8": q32,
                      "q16_other_complements_checked": [10, 12, 14]}))


if __name__ == "__main__":
    main()

"""Independent finite-field census of incomplete seven-center supports."""

from collections import Counter
from itertools import combinations, permutations
import json

from all_positive_direct_census import deletion_counter
from t1000_centers import Field


def frame_orbit(field, support):
    q, mul, inv, sub, neg = field.q, field.mul, field.inv, field.sub, field.negative

    def bracket(a, b):
        if a == b:
            return 0
        if a == q:
            return 1
        if b == q:
            return neg[1]
        return sub[a][b]

    orbit = set()
    for inf, zero, one in permutations(support, 3):
        scale = mul[bracket(one, inf)][inv[bracket(one, zero)]]
        other = tuple(sorted(mul[scale][mul[bracket(t, zero)][inv[bracket(t, inf)]]]
                             for t in support if t not in (inf, zero, one)))
        orbit.add((0, 1, *other, q))
    return orbit


def census(q):
    field = Field(q)
    six_count = deletion_counter(q)
    framed = {}
    for middle in combinations(range(2, q), 4):
        support = (0, 1, *middle, q)
        total, profile = 0, []
        for i in (2, 3, 4, 5, 0, 1, 6):
            number = six_count(support[:i] + support[i + 1:])
            if number > 3:
                break
            total += number
            if total > 7:
                break
            if number:
                profile.append(number)
        else:
            if total == 7 and len(profile) < 7:
                framed[support] = tuple(sorted(profile))

    result = Counter()
    remaining = set(framed)
    group = q * (q * q - 1)
    raw = Counter()
    representatives = []
    while remaining:
        seed = min(remaining)
        orbit = frame_orbit(field, seed)
        assert orbit <= remaining and 210 % len(orbit) == 0
        profile = framed[seed]
        assert all(framed[image] == profile for image in orbit)
        remaining.difference_update(orbit)
        stabilizer = 210 // len(orbit)
        representatives.append((profile, stabilizer, seed))
        result[profile, stabilizer] += 1
        raw[profile] += group // stabilizer
    return {
        "q": q, "modulus": field.modulus,
        "orbits": [(*key, count) for key, count in sorted(result.items())],
        "raw": list(sorted(raw.items())), "representatives": representatives,
    }


if __name__ == "__main__":
    import sys
    for q in map(int, sys.argv[1:]):
        print(json.dumps(census(q), separators=(",", ":")), flush=True)

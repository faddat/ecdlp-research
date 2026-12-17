"""Projective and Frobenius classification of the binary 0001111 profile."""

from collections import Counter
from fractions import Fraction
from functools import cache
import json

from all_positive_direct_census import deletion_counter
from conic_deletion_profiles_direct import profile
from conic_pair_census import chart_supports
from conic_profile_root_census import root_census
from incomplete_direct_orbits import frame_orbit
from t1000_centers import Field


TARGET = (0, 0, 0, 1, 1, 1, 1)


def binary_orbits(q):
    field = Field(q)
    count_deletion = deletion_counter(q)

    @cache
    def eligible(support):
        return tuple(sorted(profile(count_deletion, support))) == TARGET

    # All four successful deletions are single, so no support can be obtained
    # from a same-deletion pair. Every support has a different-deletion pair.
    representatives = {}
    membership = {}
    for kind in (2, 3, 4):
        for labels in chart_supports(field, kind):
            support = tuple(sorted(labels))
            if support in membership or not eligible(support):
                continue
            orbit = frame_orbit(field, support)
            canonical = min(orbit)
            assert orbit.isdisjoint(membership)
            assert 210 % len(orbit) == 0
            # A normalized representative can have frames not marked by a
            # selected pair, so register every frame of this projective orbit.
            membership.update((frame, canonical) for frame in orbit)
            representatives[canonical] = 210 // len(orbit)

    sigma = {}
    for support in representatives:
        squared = tuple(sorted(q if x == q else field.mul[x][x] for x in support))
        sigma[support] = membership[squared]
        assert representatives[support] == representatives[sigma[support]]
    unseen = set(representatives)
    cycles = Counter()
    cycle_representatives = []
    while unseen:
        start = min(unseen)
        point, length = start, 0
        while point in unseen:
            unseen.remove(point)
            point = sigma[point]
            length += 1
        assert point == start
        cycles[length, representatives[start]] += 1
        cycle_representatives.append((start, length, representatives[start]))
    group = q * (q * q - 1)
    mass = sum(Fraction(1, stabilizer) for stabilizer in representatives.values())
    raw, _ = root_census(q)
    assert group * mass == raw[TARGET]
    return {
        "q": q, "modulus": field.modulus,
        "projective_orbits_by_stabilizer": dict(sorted(Counter(representatives.values()).items())),
        "frobenius_cycles": [[length, stabilizer, count]
                             for (length, stabilizer), count in sorted(cycles.items())],
        "raw": raw[TARGET], "mass": str(mass),
        "frobenius_representatives": sorted(cycle_representatives),
        "representatives": [[support, stabilizer]
                            for support, stabilizer in sorted(representatives.items())],
    }


if __name__ == "__main__":
    models = [binary_orbits(32), binary_orbits(64)]
    assert [row["projective_orbits_by_stabilizer"] for row in models] == [{1: 25}, {1: 6}]
    assert [row["frobenius_cycles"] for row in models] == [[[5, 1, 5]], [[6, 1, 1]]]
    print(json.dumps({"ok": True, "models": models}, separators=(",", ":")))

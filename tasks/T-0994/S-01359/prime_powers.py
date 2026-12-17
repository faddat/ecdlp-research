"""Classify level-two seven- and eight-sets over the nonprime fields below 61.

Run alongside extension_fields.py. Codes below q encode polynomial
coefficients in base p, starting with the constant term. Code q is infinity.
"""

import json
from functools import lru_cache
from itertools import combinations, permutations

from extension_fields import Field, PARAMETERS, forbidden_by_chords


FIELDS = {
    8: (2, (1, 1, 0, 1)),
    9: (3, (1, 0, 1)),
    **PARAMETERS,
    49: (7, (1, 0, 1)),
}


def classify(q):
    field = Field(*FIELDS[q])
    assert field.q == q
    triple = (q, 0, 1)

    def bracket(x, y):
        if x == q:
            return int(y != q)
        if y == q:
            return field.negative[1]
        return field.subtract(x, y)

    @lru_cache(maxsize=4096)
    def frame(a, b, c):
        # Send (a,b,c) to (infinity,0,1) using homogeneous determinants.
        scale = field.mul[bracket(c, a)][field.inverse[bracket(c, b)]]
        return tuple(
            q if x == a else
            field.mul[field.mul[scale][bracket(x, b)]][field.inverse[bracket(x, a)]]
            for x in range(q + 1)
        )

    def key(points):
        # The first three entries of this ordered set become the anchor triple.
        a, b, c = points[:3]
        if (a, b, c) == triple:
            return points[3:]
        image = frame(a, b, c)
        return tuple(sorted(image[x] for x in points[3:]))

    def children(clean):
        result = set()
        for extra in clean:
            for x in range(extra[-1] + 1, q):
                points = triple + extra + (x,)
                # Deleting x returns the known parent. Every other deletion
                # also has to be clean because a bad configuration uses six points.
                if all(key(points[:i] + points[i + 1:]) in clean
                       for i in range(len(points) - 1)):
                    result.add(extra + (x,))
        return result

    def orbit_classes(clean, k):
        remaining = set(clean)
        reps = []
        while remaining:
            representative = min(remaining)
            points = triple + representative
            orbit = set()
            for t in permutations(points, 3):
                image = frame(*t)
                orbit.add(tuple(sorted(image[x] for x in points if x not in t)))
            if not orbit <= remaining or len(orbit) != k * (k - 1) * (k - 2):
                raise ArithmeticError("Incorrect orbit size or overlap")
            remaining.difference_update(orbit)
            reps.append(points)
        return reps

    # Store only sextuples containing infinity, 0, and 1. Each test checks the
    # determinants of the chord coefficients of three disjoint pairs.
    clean_six = {abc for abc in combinations(range(2, q), 3)
                 if not forbidden_by_chords(triple + abc, field)}
    clean_seven = children(clean_six)
    clean_eight = children(clean_seven)
    sevens = orbit_classes(clean_seven, 7)
    eights = orbit_classes(clean_eight, 8)
    for eight in eights:
        if any(forbidden_by_chords(six, field) for six in combinations(eight, 6)):
            raise ArithmeticError("Returned eight-set fails direct chord incidence")
    frame.cache_clear()
    return {
        "q": q,
        "modulus_constant_first": FIELDS[q][1],
        "anchored_sixes": len(clean_six),
        "anchored_sevens": len(clean_seven),
        "seven_classes": len(sevens),
        "anchored_eights": len(clean_eight),
        "eight_classes": len(eights),
        "eight_representatives": eights,
    }


if __name__ == "__main__":
    print(json.dumps({"ok": True, "fields": [classify(q) for q in sorted(FIELDS)]},
                     separators=(",", ":")))

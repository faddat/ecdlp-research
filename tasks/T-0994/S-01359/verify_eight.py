"""Reproduce the two independent prime-field counts and the prime-power check."""

import json
from collections import Counter
from itertools import combinations
from math import perm

from eight_independent import avoids, census, chord_rows
from eight_orbits import PrimeConic, classify
from prime_powers import FIELDS, classify as classify_extension_field


PRIMES = (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61)
EXAMPLES = ((0, 1, 2, 3, 12, 25, 27, 61), (0, 1, 2, 5, 14, 18, 46, 61))


def verify_example(points, conic, chords):
    p = conic.p
    if not all(avoids(six, chords, p) for six in combinations(points, 6)):
        raise ArithmeticError("An example has three concurrent disjoint chords")
    images = conic.normalized_images(points)
    if len(images) != perm(8, 3):
        raise ArithmeticError("Unexpected eight-set stabilizer")
    # Each new forbidden sextuple must include the newly added point.
    # The number of such sextuples is invariant under projectivities.
    extensions = Counter()
    for x in set(range(p + 1)).difference(points):
        forbidden = sum(not avoids((*five, x), chords, p)
                        for five in combinations(points, 5))
        extensions[forbidden] += 1
    if 0 in extensions or sum(extensions.values()) != 54:
        raise ArithmeticError("Unaccounted-for extension")
    return extensions, images


def main():
    rows = []
    for p in PRIMES:
        orbits = classify(p)
        deletion = census(p)
        for size, name in ((6, "sixes"), (7, "sevens"), (8, "eights")):
            if deletion["normalized_" + name] != orbits.get(size, {}).get("anchored", 0):
                raise ArithmeticError(f"The two counts disagree at p={p}, k={size}")
        eight = orbits.get(8, {})
        if p < 61 and eight.get("classes", 0):
            raise ArithmeticError("An earlier field has an eight-set")
        rows.append([p, orbits.get(7, {}).get("classes", 0),
                     eight.get("classes", 0), deletion["projective_eights"]])
    if tuple(eight["representatives"]) != EXAMPLES or rows[-1][-2:] != [2, 453840]:
        raise ArithmeticError("Incorrect threshold catalogue")
    if orbits[9]["classes"] != 0:
        raise ArithmeticError("A nine-set exists at the threshold")
    conic, chords = PrimeConic(61), chord_rows(61)
    example_data = [verify_example(points, conic, chords) for points in EXAMPLES]
    distributions = [spectrum for spectrum, _ in example_data]
    if distributions[0] == distributions[1] or not example_data[0][1].isdisjoint(example_data[1][1]):
        raise ArithmeticError("Examples were not distinguished")
    fields = [classify_extension_field(q) for q in sorted(FIELDS)]
    if any(field["eight_classes"] for field in fields):
        raise ArithmeticError("An earlier extension field has an eight-set")
    print(json.dumps({"ok": True, "first_field_order": 61, "first_prime": 61,
                      "eight_classes": 2, "projective_eights": 453840,
                      "prime_rows": rows, "extension_profiles": distributions,
                      "nonprime_rows": [[f["q"], f["seven_classes"], f["eight_classes"]]
                                        for f in fields]}))


if __name__ == "__main__":
    main()

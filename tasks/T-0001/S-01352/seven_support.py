"""Check the four-form incidence obstruction on a fixed support over F_31."""

import json
from itertools import permutations
from math import perm


FIELD_SIZE = 31
SUPPORT = (0, 1, 13, 23, 25, 27, 28)


def incidence_residue(abscissae):
    """Return the K4 cubic at edge labels in order 01, 02, 03, 12, 13, 23."""
    a, b, c, d, e, f = abscissae
    left = (d - a) * (e - c) * (f - b)
    right = (e - a) * (d - b) * (f - c)
    return (left - right) % FIELD_SIZE


def main():
    # Positive control. The forms u*x-u^2 for u=0,1,3,7 meet at x=u+v.
    control = (1, 3, 7, 4, 8, 10)
    if incidence_residue(control) != 0:
        raise ArithmeticError("The cubic failed on a realizable labeling")

    tested = 0
    vanishing = 0
    for labels in permutations(SUPPORT, 6):
        tested += 1
        vanishing += incidence_residue(labels) == 0

    if tested != perm(7, 6) or vanishing != 0:
        raise ArithmeticError("The claimed exhaustive obstruction failed")
    print(json.dumps({"ok": True, "assignments": tested, "vanishing": vanishing}))


if __name__ == "__main__":
    main()

"""Census of conic subsets with no three concurrent disjoint chords.

Points are parameters on P^1, with integer q standing for infinity.
For extension fields each integer encodes polynomial coefficients, constant
term first in base p. Uses only Python's standard library.
"""

from itertools import combinations, permutations
from math import comb
import json


PARAMETERS = {
    16: (2, (1, 1, 0, 0, 1)),
    25: (5, (2, 0, 1)),
    27: (3, (1, 2, 0, 1)),
    32: (2, (1, 0, 1, 0, 0, 1)),
}


class Field:
    def __init__(self, p, modulus):
        degree = len(modulus) - 1
        self.q = p**degree
        coefficients = [
            tuple((x // p**i) % p for i in range(degree))
            for x in range(self.q)
        ]

        def encode(values):
            return sum((c % p) * p**i for i, c in enumerate(values))

        def product(left, right):
            terms = [0] * (2 * degree - 1)
            for i, a in enumerate(left):
                for j, b in enumerate(right):
                    terms[i + j] += a * b
            for k in reversed(range(degree, len(terms))):
                for i, c in enumerate(modulus[:-1]):
                    terms[k - degree + i] -= terms[k] * c
            return encode(terms[:degree])

        self.add = [
            [encode(a + b for a, b in zip(left, right)) for right in coefficients]
            for left in coefficients
        ]
        self.negative = [row.index(0) for row in self.add]
        self.mul = [[product(a, b) for b in coefficients] for a in coefficients]
        # Finding 1 in every nonzero multiplication row also checks that
        # each chosen monic modulus defines a field.
        self.inverse = [0] + [row.index(1) for row in self.mul[1:]]

    def subtract(self, x, y):
        return self.add[x][self.negative[y]]


def forbidden_by_involutions(field):
    """A chord through [a:b:c] pairs x,y when axy+b(x+y)+c=0."""
    q, add, mul = field.q, field.add, field.mul
    neg, inverse = field.negative, field.inverse
    forbidden = set()

    def register(mates):
        assert all(mates[y] == x for x, y in enumerate(mates))
        pairs = [(1 << x) | (1 << y) for x, y in enumerate(mates) if x < y]
        for a, b, c in combinations(pairs, 3):
            forbidden.add(a | b | c)

    # a=0, b=1: infinity is fixed. The identity in characteristic 2
    # contributes no pairs and can be included.
    for c in range(q):
        register([neg[add[x][c]] for x in range(q)] + [q])
    # a=1: omit the singular classes c=b^2; infinity and -b are paired.
    for b in range(q):
        for c in range(q):
            if c == mul[b][b]:
                continue
            mates = []
            for x in range(q):
                denominator = add[x][b]
                numerator = neg[add[mul[b][x]][c]]
                mates.append(mul[numerator][inverse[denominator]] if denominator else q)
            register(mates + [neg[b]])
    return forbidden


def forbidden_by_chords(points, field):
    """Independent projective-plane test using determinants of chord rows."""
    q, add, mul, neg = field.q, field.add, field.mul, field.negative
    sub = field.subtract

    def chord(a, b):
        if q in (a, b):
            return (0, 1, neg[b if a == q else a])
        return (1, neg[add[a][b]], mul[a][b])

    first, *others = points
    for i, mate in enumerate(others):
        a = chord(first, mate)
        four = others[:i] + others[i + 1:]
        for j in (1, 2, 3):
            b = chord(four[0], four[j])
            c = chord(*(four[k] for k in (1, 2, 3) if k != j))
            cross = tuple(
                sub(mul[b[(k + 1) % 3]][c[(k + 2) % 3]],
                    mul[b[(k + 2) % 3]][c[(k + 1) % 3]])
                for k in range(3)
            )
            terms = [mul[x][y] for x, y in zip(a, cross)]
            if add[add[terms[0]][terms[1]]][terms[2]] == 0:
                return True
    return False


def six_orbit_histogram(normalized, field):
    """Partition normalized sextets into orbits by all 6*5*4 triple choices."""
    q, mul = field.q, field.mul

    def bracket(x, y):
        if x == y:
            return 0
        if x == q:
            return 1
        if y == q:
            return field.negative[1]
        return field.subtract(x, y)

    unseen = set(normalized)
    histogram = {}
    while unseen:
        points = next(iter(unseen))
        orbit = set()
        for a, b, c in permutations(points, 3):
            # [x,b][c,a] / ([x,a][c,b]) sends (a,b,c) to (infinity,0,1).
            images = []
            for x in points:
                den = mul[bracket(x, a)][bracket(c, b)]
                num = mul[bracket(x, b)][bracket(c, a)]
                images.append(mul[num][field.inverse[den]] if den else q)
            orbit.add(tuple(sorted(images)))
        assert orbit <= unseen
        unseen.difference_update(orbit)
        stabilizer, remainder = divmod(120, len(orbit))
        assert remainder == 0
        histogram[stabilizer] = histogram.get(stabilizer, 0) + 1
    return histogram


def census(q):
    field = Field(*PARAMETERS[q])
    forbidden = forbidden_by_involutions(field)
    if q == 16:
        for points in combinations(range(q + 1), 6):
            mask = sum(1 << x for x in points)
            assert forbidden_by_chords(points, field) == (mask in forbidden)

    # PGL_2 is sharply triply transitive. Every admissible set of >=3 points
    # is equivalent to one containing infinity, 0 and 1. Count all such sets
    # by extending admissible prefixes in strictly increasing order.
    counts = {3: 1}
    witnesses = {3: (q, 0, 1)}
    six_sets = []

    def extend(points, start):
        five_masks = [sum(1 << x for x in subset) for subset in combinations(points, 5)]
        for x in range(start, q):
            bit = 1 << x
            if any((bit | mask) in forbidden for mask in five_masks):
                continue
            updated = points + (x,)
            size = len(updated)
            counts[size] = counts.get(size, 0) + 1
            witnesses.setdefault(size, updated)
            if size == 6:
                six_sets.append(tuple(sorted(updated)))
            extend(updated, x + 1)

    extend((q, 0, 1), 2)
    maximum = max(counts)
    assert all(not forbidden_by_chords(s, field) for s in combinations(witnesses[maximum], 6))
    totals = {}
    for n in range(6, max(maximum + 2, 9)):
        total, remainder = divmod(counts.get(n, 0) * comb(q + 1, 3), comb(n, 3))
        assert remainder == 0
        totals[n] = total
    histogram = six_orbit_histogram(six_sets, field)
    group_order = q * (q**2 - 1)
    assert sum(count * (group_order // stab) for stab, count in histogram.items()) == totals[6]
    return {
        "q": q,
        "forbidden_six_sets": len(forbidden),
        "normalized": counts,
        "projective_counts": totals,
        "six_orbits_by_stabilizer_order": histogram,
        "maximum": maximum,
        "witness_infinity_encoded_as_q": witnesses[maximum],
    }


if __name__ == "__main__":
    for order in PARAMETERS:
        print(json.dumps(census(order)), flush=True)

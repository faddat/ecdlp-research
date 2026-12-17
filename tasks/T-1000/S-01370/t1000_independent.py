"""Independent raw conic census by determinants of triple matchings, using the standard library."""

import json
from collections import Counter
from itertools import combinations, product
from math import comb


class Arithmetic:
    """Labels encode coefficients from constant to leading in base p."""

    def __init__(self, p, modulus):
        n = len(modulus) - 1
        self.q = q = p ** n
        coeff = [tuple((i // (p ** j)) % p for j in range(n)) for i in range(q)]

        def pack(row):
            return sum((c % p) * p ** j for j, c in enumerate(row))

        def product(a, b):
            out = [0] * (2 * n - 1)
            for j, x in enumerate(a):
                for k, y in enumerate(b):
                    out[j+k] += x*y
            for j in range(len(out)-1, n-1, -1):
                for k in range(n):
                    out[j-n+k] -= out[j] * modulus[k]
            return pack(out[:n])

        self.add = [[pack(x+y for x, y in zip(a, b)) for b in coeff] for a in coeff]
        self.neg = [pack(-x for x in a) for a in coeff]
        self.mul = [[product(a, b) for b in coeff] for a in coeff]
        assert all(len(set(row)) == q for row in self.mul[1:])


def matchings(labels):
    if not labels:
        yield ()
        return
    for i in range(1, len(labels)):
        for tail in matchings(labels[1:i] + labels[i+1:]):
            yield ((labels[0], labels[i]),) + tail


def prime_stabilizer(p, representative, expected_orbit):
    support = frozenset(representative)
    orbits = set()
    stabilizer = []
    for matrix in product(range(p), repeat=4):
        a, b, c, d = matrix
        if (a*d - b*c) % p == 0 or next(x for x in matrix if x) != 1:
            continue
        def image(t):
            num, den = (a, c) if t == p else ((a*t+b) % p, (c*t+d) % p)
            return num * pow(den, -1, p) % p if den else p
        mapped = frozenset(map(image, representative))
        orbits.add(mapped)
        if mapped == support:
            stabilizer.append(matrix)
    assert orbits == set(map(frozenset, expected_orbit))
    return stabilizer


def census(p, modulus):
    ar = Arithmetic(p, modulus)
    q, add, neg, mul = ar.q, ar.add, ar.neg, ar.mul
    points = range(q + 1)  # Label q stands for infinity.
    masks = [1 << x for x in points]
    sub = [[add[x][neg[y]] for y in range(q)] for x in range(q)]
    lines = [[None] * (q+1) for _ in points]
    for t, u in combinations(points, 2):
        lines[t][u] = (t, neg[1], 0) if u == q else (mul[t][u], neg[add[t][u]], 1)

    def cross(a, b):
        return (sub[mul[a[1]][b[2]]][mul[a[2]][b[1]]],
                sub[mul[a[2]][b[0]]][mul[a[0]][b[2]]],
                sub[mul[a[0]][b[1]]][mul[a[1]][b[0]]])

    def dot(a, b):
        return add[add[mul[a[0]][b[0]]][mul[a[1]][b[1]]]][mul[a[2]][b[2]]]

    pairs = list(combinations(range(6), 2))
    template = [tuple(pairs.index(edge) for edge in matching) for matching in matchings(tuple(range(6)))]
    assert len(set(template)) == 15
    six_counts = {}
    for six in combinations(points, 6):
        chords = [lines[six[i]][six[j]] for i, j in pairs]
        count = sum(dot(cross(chords[i], chords[j]), chords[k]) == 0 for i, j, k in template)
        six_counts[sum(masks[x] for x in six)] = count

    positive = Counter()
    extremizers = []
    for seven in combinations(points, 7):
        bits = [masks[x] for x in seven]
        mask = sum(bits)
        counts = [six_counts[mask ^ bit] for bit in bits]
        if all(counts):
            positive[sum(counts)] += 1
            if max(counts) == 1:
                extremizers.append(seven)
    result = {"q": q, "raw_seven": comb(q+1, 7), "all_positive": sum(positive.values()),
              "positive_center_histogram": dict(sorted(positive.items())),
              "exactly_seven_centers": len(extremizers)}
    if extremizers:
        representative = extremizers[0]
        result["representative"] = representative
        centers = []
        for omitted in representative:
            six = tuple(t for t in representative if t != omitted)
            witnesses = []
            for edges in matchings(six):
                a, b, c = [lines[i][j] for i, j in edges]
                center = cross(a, b)
                if dot(center, c) == 0:
                    pivot = next(x for x in center if x)
                    inverse = mul[pivot].index(1)
                    witnesses.append(tuple(mul[inverse][x] for x in center))
            assert len(witnesses) == 1
            centers.extend(witnesses)
        assert len(set(centers)) == 7
        result["centers_by_deleted_label"] = centers
        if p == q:
            result["stabilizer"] = prime_stabilizer(p, representative, extremizers)
    return result


def run_census():
    fields = [(7, [0, 1]), (2, [1, 1, 0, 1]), (3, [1, 0, 1]),
              (11, [0, 1]), (13, [0, 1])]
    rows = []
    for p, modulus in fields:
        counts = census(p, modulus)
        rows.append(counts)
        if counts["exactly_seven_centers"]:
            return rows
    raise AssertionError("The specified field range did not attain seven centers.")


if __name__ == "__main__":
    print(json.dumps(run_census()))

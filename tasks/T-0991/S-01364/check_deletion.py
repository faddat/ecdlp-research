from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from math import comb


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def pairings(items):
    if not items:
        yield ()
        return
    head, *rest = items
    for index, partner in enumerate(rest):
        for remaining in pairings(rest[:index] + rest[index + 1 :]):
            yield ((head, partner), *remaining)


def frame_histogram(prime):
    points = [(1, t, t * t % prime) for t in range(prime)]
    points.append((0, 0, 1))
    chords = {pair: cross(*(points[i] for i in pair)) for pair in combinations(range(prime + 1), 2)}
    matchings = list(pairings(range(6)))
    assert len(set(matchings)) == 15

    @lru_cache(maxsize=None)
    def realizable(labels):
        for (i, j), (k, m), (n, o) in matchings:
            intersection = cross(chords[labels[i], labels[j]], chords[labels[k], labels[m]])
            if sum(a * b for a, b in zip(intersection, chords[labels[n], labels[o]])) % prime == 0:
                return True
        return False

    histogram = Counter()
    for other in combinations(range(2, prime), 4):
        support = (0, 1, *other, prime)
        histogram[sum(map(realizable, combinations(support, 6)))] += 1
    assert sum(histogram.values()) == comb(prime - 2, 4)
    numerator = prime * (prime - 1) * (prime - 6)
    assert all(count * numerator % 210 == 0 for count in histogram.values())
    return [histogram[i] for i in range(8)], [histogram[i] * numerator // 210 for i in range(8)]


if __name__ == '__main__':
    expected = {
        7: [0, 0, 0, 0, 0, 0, 0, 5],
        11: [0, 0, 0, 0, 0, 126, 0, 0],
        13: [0, 0, 0, 0, 0, 0, 0, 330],
        17: [0, 0, 0, 105, 0, 1050, 0, 210],
        19: [0, 35, 0, 630, 0, 1575, 0, 140],
        23: [0, 105, 840, 1260, 1680, 1995, 0, 105],
        29: [0, 1365, 3150, 5670, 4830, 2205, 0, 330],
        31: [210, 2590, 4200, 8610, 5670, 2226, 0, 245],
        37: [1470, 7070, 16380, 15540, 8190, 3570, 0, 140],
    }
    affine_31 = [23250, 286750, 465000, 953250, 627750, 246450, 0, 27125]
    for prime, target in expected.items():
        projective, affine = frame_histogram(prime)
        assert projective == target, (prime, projective)
        assert sum(affine) == comb(prime, 7)
        if prime == 31:
            assert affine == affine_31
    print(json.dumps({"ok": True, "primes": list(expected), "affine_31": affine_31}))

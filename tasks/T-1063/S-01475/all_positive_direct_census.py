"""Independent determinant census for all seven deletions over finite fields."""

from collections import Counter
from functools import cache
from itertools import combinations
import json

from odd_stabilizer import pairings
from t1000_centers import Field


PAIRINGS = tuple(pairings(tuple(range(6))))


def deletion_counter(q):
    field = Field(q)
    m, s, n, add = field.mul, field.sub, field.negative, field.add
    chords = {
        (a, b): ((n[a], 1, 0) if b == q else (m[a][b], n[add[a][b]], 1))
        for a, b in combinations(range(q + 1), 2)
    }

    def six_count(six):
        support = {(i, j): chords[six[i], six[j]] for i, j in combinations(range(6), 2)}
        count = 0
        for first, second, third in PAIRINGS:
            x, y, z = support[first]
            a, b, c = support[second]
            u, v, w = support[third]
            # Use two row differences when all three chords are finite.
            if z == c == w == 1:
                concurrent = m[s[x][u]][s[b][v]] == m[s[a][u]][s[y][v]]
            else:
                left = add[add[m[x][m[b][w]]][m[y][m[c][u]]]][m[z][m[a][v]]]
                right = add[add[m[x][m[c][v]]][m[y][m[a][w]]]][m[z][m[b][u]]]
                concurrent = left == right
            count += concurrent
        return count

    anchored_count = cache(six_count)

    def count(six):
        # A face with all three frame labels occurs in several framed sets.
        # A face missing one frame label belongs to exactly one framed set.
        if six[0] == 0 and six[1] == 1 and six[-1] == q:
            return anchored_count(six)
        return six_count(six)

    return count


def census(q):
    six_count = deletion_counter(q)
    histogram = Counter()
    for middle in combinations(range(2, q), 4):
        seven = (0, 1, *middle, q)
        total = 0
        for omitted in (0, 6, 1, 2, 3, 4, 5):
            number = six_count(seven[:omitted] + seven[omitted + 1:])
            if not number:
                break
            total += number
        else:
            histogram[total] += 1
    group = q * (q * q - 1)
    assert all(value * group % 210 == 0 for value in histogram.values())
    return {total: count * group // 210 for total, count in sorted(histogram.items())}


if __name__ == "__main__":
    import sys
    for order in map(int, sys.argv[1:]):
        print(json.dumps({"q": order, "raw": census(order)}), flush=True)

"""Compare matching determinants with direct intersections in small projective planes."""

import json
from itertools import combinations
from math import comb


class Field:
    def __init__(self, q, modulus=None):
        self.q = q
        if modulus is None:
            self.add = [[(a + b) % q for b in range(q)] for a in range(q)]
            self.neg = [(-a) % q for a in range(q)]
            self.mul = [[a * b % q for b in range(q)] for a in range(q)]
        else:
            def polynomial_product(a, b):
                result = 0
                while b:
                    if b & 1:
                        result ^= a
                    b >>= 1
                    a <<= 1
                    if a & q:
                        a ^= modulus
                return result

            self.add = [[a ^ b for b in range(q)] for a in range(q)]
            self.neg = list(range(q))
            self.mul = [[polynomial_product(a, b) for b in range(q)] for a in range(q)]
        if any(1 not in row for row in self.mul[1:]):
            raise ArithmeticError("Nonzero field element without inverse")

    def cross(self, u, v):
        mul, add, neg = self.mul, self.add, self.neg
        return tuple(add[mul[u[i]][v[j]]][neg[mul[u[j]][v[i]]]]
                     for i, j in ((1, 2), (2, 0), (0, 1)))

    def dot(self, u, v):
        mul, add = self.mul, self.add
        return add[add[mul[u[0]][v[0]]][mul[u[1]][v[1]]]][mul[u[2]][v[2]]]


def partitions(indices):
    if not indices:
        yield ()
        return
    a, *others = indices
    for i, b in enumerate(others):
        for tail in partitions(others[:i] + others[i + 1:]):
            yield ((a, b),) + tail


PAIRINGS = tuple(partitions(list(range(6))))


def census(field):
    q, add, mul = field.q, field.add, field.mul
    infinity = q
    line = [(1, a) for a in range(q)] + [(0, 1)]
    conic = [(mul[s][s], mul[s][t], mul[t][t]) for s, t in line]
    plane = ([(1, b, c) for b in range(q) for c in range(q)]
             + [(0, 1, c) for c in range(q)] + [(0, 0, 1)])
    on_conic = sum(1 << i for i, (x, y, z) in enumerate(plane)
                   if mul[x][z] == mul[y][y])
    assert on_conic.bit_count() == q + 1
    point_indices = range(q + 1)

    lines, rows = {}, {}
    for a, b in combinations(point_indices, 2):
        # Actual secant from two plane points, scanned against the entire plane.
        join = field.cross(conic[a], conic[b])
        mask = sum(1 << i for i, point in enumerate(plane) if field.dot(join, point) == 0)
        if mask.bit_count() != q + 1 or (mask & on_conic).bit_count() != 2:
            raise ArithmeticError("Incorrect secant incidence")
        lines[a, b] = mask
        # Separately compute the unsigned row used by the algebraic certificate.
        s, t = line[a]
        u, v = line[b]
        rows[a, b] = (mul[s][u], add[mul[s][v]][mul[t][u]], mul[t][v])

    centers = {}
    matching_zeros = 0
    control = {}
    for six in combinations(point_indices, 6):
        occupied = 0
        for ij, kl, mn in PAIRINGS:
            ab, cd, ef = ((six[i], six[j]) for i, j in (ij, kl, mn))
            common = lines[ab] & lines[cd] & lines[ef]
            determinant = field.dot(rows[ab], field.cross(rows[cd], rows[ef]))
            if bool(common) != (determinant == 0):
                raise ArithmeticError("Disagreement on concurrence")
            if common & on_conic or common.bit_count() > 1:
                raise ArithmeticError("Common center on the conic or not unique")
            if occupied & common:
                raise ArithmeticError("Two partitions produce the same center")
            if common:
                matching_zeros += 1
                if infinity in six and "concurrent" not in control:
                    control["concurrent"] = [ab, cd, ef, plane[common.bit_length() - 1]]
            occupied |= common
        centers[six] = occupied
        if not occupied and infinity in six and "no_concurrent_partition" not in control:
            control["no_concurrent_partition"] = six

    histogram = [0] * 8
    for seven in combinations(point_indices, 7):
        seen, positive = 0, 0
        for six in combinations(seven, 6):
            mask = centers[six]
            if seen & mask:
                raise ArithmeticError("One center witnesses two different deletions")
            seen |= mask
            positive += bool(mask)
        histogram[positive] += 1
    if histogram[6] or sum(histogram) != comb(q + 1, 7):
        raise ArithmeticError("Seven-point deletion check failed")
    return {"field_order": q, "matching_tests": len(centers) * len(PAIRINGS),
            "concurrent_matchings": matching_zeros, "seven_sets": sum(histogram),
            "deletion_histogram": histogram, "controls_with_infinity": control}


def main():
    if len(set(PAIRINGS)) != 15:
        raise ArithmeticError("Incorrect matching list")
    rows = [census(Field(7)), census(Field(8, 0b1011)), census(Field(11)),
            census(Field(13)), census(Field(16, 0b10011))]
    assert any("no_concurrent_partition" in r["controls_with_infinity"] for r in rows)
    print(json.dumps({"ok": True, "fields": len(rows),
                      "matching_tests": sum(r["matching_tests"] for r in rows),
                      "seven_sets": sum(r["seven_sets"] for r in rows), "rows": rows}))


if __name__ == "__main__":
    main()

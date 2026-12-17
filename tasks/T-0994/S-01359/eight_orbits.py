"""Classify small projective conic sets with no three concurrent disjoint chords."""

import json
from functools import lru_cache
from itertools import combinations, permutations
from math import isqrt


class PrimeConic:
    """Finite points are 0,...,p-1, and p denotes the point at infinity."""

    def __init__(self, p):
        self.p = p
        self.inv = [0] + [pow(x, -1, p) for x in range(1, p)]
        self.full = (1 << (p + 1)) - 1
        # The lifetime of both caches is one field.
        self.frame = lru_cache(maxsize=4096)(self._frame)
        self.blocked_by_five = lru_cache(maxsize=16384)(self._blocked_by_five)

    def bracket(self, x, y):
        if x == self.p:
            return int(y != self.p)
        if y == self.p:
            return -1
        return x - y

    def _frame(self, a, b, c):
        """Return the homography sending (a,b,c) to (infinity,0,1)."""
        p = self.p
        scale = self.bracket(c, a) * self.inv[self.bracket(c, b) % p] % p
        return tuple(
            p if x == a else
            scale * self.bracket(x, b) * self.inv[self.bracket(x, a) % p] % p
            for x in range(p + 1)
        )

    def normalized_images(self, points):
        images = set()
        for a, b, c in permutations(points, 3):
            image = self.frame(a, b, c)
            images.add(tuple(sorted(image[x] for x in points)))
        return images

    def chord(self, a, b):
        if self.p in (a, b):
            return (0, 1, b if a == self.p else a)
        return (1, a + b, a * b % self.p)

    def _blocked_by_five(self, points):
        """Complete two disjoint chords by the chord through the fifth point."""
        p = self.p
        excluded = 0
        for w in points:
            a, b, c, d = (x for x in points if x != w)
            for left, right in (((a, b), (c, d)), ((a, c), (b, d)),
                                ((a, d), (b, c))):
                x, y, z = self.chord(*left)
                u, v, t = self.chord(*right)
                constant, middle, product = y*t-z*v, z*u-x*t, x*v-y*u
                if w == p:
                    numerator, denominator = -middle, product
                else:
                    numerator = -(constant + middle*w)
                    denominator = middle + product*w
                denominator %= p
                # The intersection of the first two chords is off the conic.
                # Pairing with w is consequently a nonsingular homography.
                if not denominator and not numerator % p:
                    raise ArithmeticError("Degenerate chord completion")
                mate = numerator * self.inv[denominator] % p if denominator else p
                excluded |= 1 << mate
        return excluded

    def children(self, points):
        excluded = sum(1 << x for x in points)
        for five in combinations(points, 5):
            excluded |= self.blocked_by_five(five)
        available = self.full & ~excluded
        while available:
            bit = available & -available
            x = bit.bit_length() - 1
            yield tuple(sorted((*points, x)))
            available ^= bit

    def extend_classes(self, parents):
        covered = set()
        representatives = []
        for parent in parents:
            for child in self.children(parent):
                if child in covered:
                    continue
                images = self.normalized_images(child)
                if child not in images or not images.isdisjoint(covered):
                    raise ArithmeticError("Overlapping projective orbits")
                covered.update(images)
                representatives.append(min(images))
        return sorted(representatives), len(covered)


def classify(p):
    conic = PrimeConic(p)
    representatives = [(0, 1, p)]
    levels = {}
    for k in range(4, 10):
        representatives, anchored = conic.extend_classes(representatives)
        levels[k] = {"classes": len(representatives), "anchored": anchored}
        if k >= 8:
            levels[k]["representatives"] = representatives
        if not representatives:
            break
    conic.frame.cache_clear()
    conic.blocked_by_five.cache_clear()
    return levels


def main():
    rows = {}
    for p in range(7, 332):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        rows[p] = classify(p)
        if rows[p].get(8, {}).get("classes", 0):
            print(json.dumps({"ok": True, "first_prime": p, "rows": rows}))
            return
    raise ArithmeticError("No eight-set found in search interval")


if __name__ == "__main__":
    main()

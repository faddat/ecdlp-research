"""Fresh stdlib verifier for partial u=x^3 differential addition.

The exhaustive census uses scalar pairs.  A second implementation constructs
the partial map by lifting field-coordinate classes, without discrete logs.
All curves are deliberately small synthetic arithmetic examples.
"""
from collections import Counter
from fractions import Fraction
import json
from math import isqrt
import random
import time


CURVES = [(1021, 10, 1069), (1033, 5, 1087), (1039, 6, 1033),
          (1051, 3, 1093), (1063, 3, 1129), (2029, 10, 1951)]
INVALID = "INVALID"
EXCEPTION = "EXCEPTION"


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


class Curve:
    def __init__(self, p, b):
        assert prime(p) and p > 3 and b % p
        self.p, self.b = p, b
        square_roots = {}
        for y in range(p):
            square_roots.setdefault(y * y % p, []).append(y)
        self.points = [(x, y) for x in range(p)
                       for y in square_roots.get((x ** 3 + b) % p, [])]
        self.lifts = {}
        for point in self.points:
            self.lifts.setdefault(self.u(point), []).append(point)
        self.values = sorted(self.lifts)
        self.index = {value: i for i, value in enumerate(self.values)}
        self.m = len(self.values)

    def u(self, point):
        return None if point is None else pow(point[0], 3, self.p)

    def neg(self, point):
        return None if point is None else (point[0], -point[1] % self.p)

    def add(self, left, right):
        if left is None:
            return right
        if right is None:
            return left
        x, y = left
        z, t = right
        if x == z:
            if (y + t) % self.p == 0:
                return None
            slope = (3 * x * x) * pow(2 * y, -1, self.p) % self.p
        else:
            slope = (t - y) * pow(z - x, -1, self.p) % self.p
        out_x = (slope * slope - x - z) % self.p
        return out_x, (slope * (x - out_x) - y) % self.p

    def key(self, left, right, difference):
        return left + self.m * (right + self.m * difference)

    def partial(self, u, v, w):
        """Return a field value, EXCEPTION, or INVALID for every input.

        Input coordinates use canonical integers in [0,p).  None is not a
        finite admissible coordinate.  The point-at-infinity and P=+-Q cases
        are outside this task's domain.  Lifts are found by field enumeration,
        rather than by knowing the discrete logs of an input.
        """
        if any(type(value) is not int or value not in self.lifts
               for value in (u, v, w)):
            return INVALID
        a = self.lifts[u][0]
        outputs = set()
        for b in self.lifts[v]:
            if b == a or b == self.neg(a):
                continue
            if self.u(self.add(a, self.neg(b))) == w:
                outputs.add(self.u(self.add(a, b)))
        if not outputs:
            return INVALID
        if len(outputs) > 1:
            return EXCEPTION
        return next(iter(outputs))

    def build_partial_table(self):
        """Batch the same orbit-lifting rule for all valid first two inputs."""
        table = {}
        candidates = 0
        for ui, u in enumerate(self.values):
            a = self.lifts[u][0]
            neg_a = self.neg(a)
            for vi, v in enumerate(self.values):
                for b in self.lifts[v]:
                    if b == a or b == neg_a:
                        continue
                    candidates += 1
                    wi = self.index[self.u(self.add(a, self.neg(b)))]
                    zi = self.index[self.u(self.add(a, b))]
                    key = self.key(ui, vi, wi)
                    if key not in table:
                        table[key] = zi
                    elif table[key] != zi:
                        table[key] = -1
        return table, candidates


def classify(r):
    lam = next(a for a in range(2, r) if (a * a + a + 1) % r == 0)
    units = {sign * pow(lam, k, r) % r for sign in (-1, 1) for k in range(3)}
    assert len(units) == 6
    ratios = {}
    for nu in sorted(units - {1}):
        for rho in sorted(units - {1, nu}):
            s = (1 - rho) * pow(nu - rho, -1, r) % r
            assert s not in (0, 1, r - 1) and s not in ratios
            quotient = (1 + nu * s) * pow(1 + s, -1, r) % r
            ratios[s] = quotient not in units
    assert len(ratios) == 20 and sum(ratios.values()) == 12
    return lam, ratios


def verify(p, b, r):
    assert prime(r) and r >= 1000
    curve = Curve(p, b)
    assert len(curve.points) + 1 == r
    assert curve.m == (r - 1) // 6
    assert all(len(lifts) == 6 for lifts in curve.lifts.values())
    generator = curve.points[0]
    scalar_points = [None]
    current = generator
    for _ in range(1, r):
        assert current is not None
        assert (current[1] ** 2 - current[0] ** 3 - b) % p == 0
        scalar_points.append(current)
        current = curve.add(current, generator)
    assert current is None and len(set(scalar_points)) == r
    scalar_u = [None] + [curve.index[curve.u(point)] for point in scalar_points[1:]]

    table, candidates = curve.build_partial_table()
    fibers = {}
    conflict_outputs = {}
    pairs = 0
    conflict_pairs = 0
    for i in range(1, r):
        for j in range(i + 1, r):
            if i + j == r:
                continue
            pairs += 1
            key = curve.key(scalar_u[i], scalar_u[j], scalar_u[(i - j) % r])
            result = scalar_u[(i + j) % r]
            fibers[key] = fibers.get(key, 0) + 1
            prediction = table[key]
            if prediction == -1:
                conflict_pairs += 1
                histogram = conflict_outputs.setdefault(key, {})
                histogram[result] = histogram.get(result, 0) + 1
            else:
                assert prediction == result
    assert fibers.keys() == table.keys()
    fiber_histogram = Counter(fibers.values())
    conflicts = len(conflict_outputs)
    assert pairs == (r - 1) * (r - 3) // 2
    assert len(table) == (r - 1) * (r - 13) // 6
    assert conflicts == r - 1 == sum(value == -1 for value in table.values())
    assert conflict_pairs == 6 * (r - 1)
    assert all(sorted(hist.values()) == [3, 3] for hist in conflict_outputs.values())
    assert set(fiber_histogram) == {3, 6}
    assert fiber_histogram[6] == 10 * curve.m
    assert Fraction(conflicts, len(table)) == Fraction(6, r - 13)
    assert Fraction(conflict_pairs, pairs) == Fraction(12, r - 3)
    assert Fraction(conflicts, pairs) == Fraction(2, r - 3)

    lam, ratios = classify(r)
    inverse = [None] + [pow(i, -1, r) for i in range(1, r)]
    for i in range(1, r):
        for s, is_conflicting in ratios.items():
            j = i * s % r
            key = curve.key(scalar_u[i], scalar_u[j], scalar_u[(i - j) % r])
            assert (table[key] == -1) == is_conflicting
    # Every conflicting lift is covered by a classified scalar ratio.
    for i in range(1, r):
        for j in range(i + 1, r):
            if i + j == r:
                continue
            key = curve.key(scalar_u[i], scalar_u[j], scalar_u[(i - j) % r])
            if table[key] == -1:
                assert ratios.get(j * inverse[i] % r) is True

    rng = random.Random(p * 10000 + b)
    random_checks = 3000
    random_exceptions = 0
    for _ in range(random_checks):
        i = rng.randrange(1, r)
        j = rng.randrange(1, r)
        while j == i or j == r - i:
            j = rng.randrange(1, r)
        u = curve.u(scalar_points[i])
        v = curve.u(scalar_points[j])
        w = curve.u(scalar_points[(i - j) % r])
        actual = curve.partial(u, v, w)
        key = curve.key(curve.index[u], curve.index[v], curve.index[w])
        expected = EXCEPTION if table[key] == -1 else curve.values[table[key]]
        assert actual == expected
        if actual == EXCEPTION:
            random_exceptions += 1
        else:
            assert actual == curve.u(scalar_points[(i + j) % r])
    for value in (-1, p, None, "bad", True):
        assert curve.partial(value, curve.values[0], curve.values[0]) == INVALID
    missing_key = next(key for key in range(curve.m ** 3) if key not in table)
    ui = missing_key % curve.m
    vi = (missing_key // curve.m) % curve.m
    wi = missing_key // (curve.m ** 2)
    assert curve.partial(curve.values[ui], curve.values[vi], curve.values[wi]) == INVALID

    return {
        "p": p, "b": b, "r": r, "generator": generator,
        "admissible_pairs": pairs, "distinct_triples": len(table),
        "nonconflicting_triples": len(table) - conflicts,
        "conflicting_triples": conflicts, "conflicting_pairs": conflict_pairs,
        "fiber_size_histogram": dict(sorted(fiber_histogram.items())),
        "uniform_triple_exception_rate": str(Fraction(conflicts, len(table))),
        "uniform_pair_exception_rate": str(Fraction(conflict_pairs, pairs)),
        "mixed_denominator_ratio": str(Fraction(conflicts, pairs)),
        "field_lift_candidates": candidates, "scalar_lambda": lam,
        "special_ratios": len(ratios), "conflicting_ratios": sum(ratios.values()),
        "random_checks": random_checks, "random_exceptions": random_exceptions,
        "invalid_semantics_checked": True,
    }


def main():
    start = time.perf_counter()
    results = [verify(*parameters) for parameters in CURVES]
    print(json.dumps({"ok": True, "curves": len(results), "results": results,
                      "runtime_seconds": round(time.perf_counter() - start, 3)},
                     separators=(",", ":")))


if __name__ == "__main__":
    main()

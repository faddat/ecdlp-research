from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, isqrt


def prime_power(order):
    prime = next((d for d in range(2, isqrt(order) + 1) if order % d == 0), order)
    degree = 0
    while order % prime == 0:
        order //= prime
        degree += 1
    return (prime, degree) if order == 1 else None


def remainder(coefficients, divisor, prime):
    result = list(coefficients)
    degree = len(divisor) - 1
    for i in range(len(result) - 1, degree - 1, -1):
        leading = result[i]
        for j, coefficient in enumerate(divisor):
            result[i - degree + j] = (result[i - degree + j] - leading * coefficient) % prime
    return result[:degree]


class Field:
    """Use integers as base-p coefficient vectors, lowest degree first."""

    def __init__(self, q):
        p, degree = prime_power(q)
        self.q = q
        self.p = p
        self.degree = degree
        if degree == 1:
            self.modulus = None
            self.add = [[(a + b) % p for b in range(q)] for a in range(q)]
            self.mul = [[a * b % p for b in range(q)] for a in range(q)]
            self.negative = [(-a) % p for a in range(q)]
        else:
            divisors = [(*coefficients, 1) for d in range(1, degree // 2 + 1)
                        for coefficients in product(range(p), repeat=d)]
            self.modulus = next((*coefficients, 1) for coefficients in product(range(p), repeat=degree)
                                if all(any(remainder((*coefficients, 1), g, p)) for g in divisors))
            digits = [tuple(a // p ** i % p for i in range(degree)) for a in range(q)]

            def encode(coefficients):
                return sum((c % p) * p ** i for i, c in enumerate(coefficients))

            def multiply(a, b):
                coefficients = [0] * (2 * degree - 1)
                for i, u in enumerate(a):
                    for j, v in enumerate(b):
                        coefficients[i + j] += u * v
                return encode(remainder(coefficients, self.modulus, p))

            self.add = [[encode(u + v for u, v in zip(a, b)) for b in digits] for a in digits]
            self.mul = [[multiply(a, b) for b in digits] for a in digits]
            self.negative = [encode(-u for u in a) for a in digits]
        self.sub = [[self.add[a][self.negative[b]] for b in range(q)] for a in range(q)]
        self.inv = [0] + [self.mul[a].index(1) for a in range(1, q)]

    def div(self, numerator, denominator):
        if denominator == 0:
            raise ZeroDivisionError
        return self.mul[numerator][self.inv[denominator]]


def center_witnesses(field):
    """Index six-subsets by the off-conic points where three of their chords meet."""
    q, add, mul, neg = field.q, field.add, field.mul, field.negative
    chords = []
    for u, v in combinations(range(q + 1), 2):
        line = (neg[u], 1, 0) if v == q else (mul[u][v], neg[add[u][v]], 1)
        chords.append((u, v, line))

    points = [(1, b, c) for b in range(q) for c in range(q)]
    points.extend((0, 1, c) for c in range(q))
    points.append((0, 0, 1))
    by_six = defaultdict(list)
    center_count = 0
    for a, b, c in points:
        if mul[a][c] == mul[b][b]:
            continue
        center_count += 1
        incident = []
        used = 0
        for u, v, (l, m, n) in chords:
            if add[add[mul[a][l]][mul[b][m]]][mul[c][n]] == 0:
                mask = (1 << u) | (1 << v)
                assert used & mask == 0
                used |= mask
                incident.append((mask, (u, v)))
        for triple in combinations(incident, 3):
            (mask1, edge1), (mask2, edge2), (mask3, edge3) = triple
            by_six[mask1 | mask2 | mask3].append(((a, b, c), (edge1, edge2, edge3)))
    assert center_count == q * q
    return by_six


def frame_census(field, witnesses):
    q = field.q
    all_positive = Counter()
    hits = []
    for unframed in combinations(range(2, q), 4):
        support = (0, 1, *unframed, q)
        full_mask = sum(1 << x for x in support)
        counts = [len(witnesses.get(full_mask ^ (1 << x), ())) for x in support]
        if all(counts):
            total = sum(counts)
            all_positive[total] += 1
            if total == 7:
                hits.append(support)
    return all_positive, hits


def raw_histogram(field, histogram):
    q = field.q
    group_size = q * (q * q - 1)
    assert all(value * group_size % 210 == 0 for value in histogram.values())
    return {key: value * group_size // 210 for key, value in sorted(histogram.items())}


if __name__ == '__main__':
    for q in range(6, 40):
        if prime_power(q) is None:
            continue
        field = Field(q)
        witnesses = center_witnesses(field)
        histogram, hits = frame_census(field, witnesses)
        raw = raw_histogram(field, histogram)
        print(q, field.modulus, comb(q + 1, 7), raw, hits[:5], flush=True)
        if hits:
            mask = sum(1 << x for x in hits[0])
            for x in hits[0]:
                print(x, witnesses[mask ^ (1 << x)], flush=True)
            break

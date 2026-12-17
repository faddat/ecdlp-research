"""Certify the involution-symmetric cubic family over the real seventh-root field."""

from collections import Counter
from itertools import combinations
import json

from odd_stabilizer import pairings as matchings


zero = (0, 0, 0)
one = (1, 0, 0)
t = (0, 1, 0)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def subtract(a, b):
    return add(a, neg(b))


def multiply(a, b):
    result = [0] * 5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    for i in (4, 3):
        value = result[i]
        result[i - 1] -= value
        result[i - 2] += 2 * value
        result[i - 3] += value
    return tuple(result[:3])


def scale(a, k):
    return tuple(k * x for x in a)


def substitute(a, root):
    return add(add((a[0], 0, 0), scale(root, a[1])), scale(multiply(root, root), a[2]))


def determinant(r1, r2, r3, product, minus, plus):
    a, b, c = r1
    d, e, f = r2
    g, h, i = r3
    return plus(minus(product(a, minus(product(e, i), product(f, h))),
                      product(b, minus(product(d, i), product(f, g)))),
                product(c, minus(product(d, h), product(e, g))))


def norm(element):
    images = [multiply(element, x) for x in (one, t, (0, 0, 1))]
    return determinant(*images, lambda a, b: a * b, lambda a, b: a - b, lambda a, b: a + b)


def chord(u, v):
    if u is None:
        return (neg(v), one, zero)
    if v is None:
        return (neg(u), one, zero)
    return (multiply(u, v), neg(add(u, v)), one)


def cross(u, v):
    return tuple(subtract(multiply(u[(i + 1) % 3], v[(i + 2) % 3]),
                          multiply(u[(i + 2) % 3], v[(i + 1) % 3])) for i in range(3))


def prime_divisors(n):
    assert n != 0
    n = abs(n)
    result = set()
    divisor = 2
    while divisor * divisor <= n:
        if n % divisor == 0:
            result.add(divisor)
            while n % divisor == 0:
                n //= divisor
        divisor += 1
    if n > 1:
        result.add(n)
    return result


def run():
    a = (-1, -2, 2)
    b = (1, 2, 0)
    assert multiply(add(one, scale(a, 3)), b) == multiply(a, subtract(one, a))
    assert add(subtract(subtract(multiply(multiply(a, a), a), scale(multiply(a, a), 9)), a), one) == zero
    conjugate = subtract(multiply(t, t), scale(one, 2))
    assert multiply(b, substitute(a, conjugate)) == one
    assert multiply(b, substitute(b, conjugate)) == neg(a)
    finite = (one, neg(one), a, neg(a), b, neg(b))
    labels = finite + (None,)
    degeneracy_primes = set()
    for x, y in combinations(finite, 2):
        degeneracy_primes.update(prime_divisors(norm(subtract(x, y))))

    output = []
    centers = []
    for omitted in range(7):
        labels_remaining = tuple(i for i in range(7) if i != omitted)
        baseline = []
        valuations = Counter()
        for pairs in matchings(labels_remaining):
            rows = [chord(labels[i], labels[j]) for i, j in pairs]
            value = determinant(*rows, multiply, subtract, add)
            if value == zero:
                baseline.append(pairs)
            else:
                valuations[abs(norm(value))] += 1
        assert len(baseline) == 1, (omitted, baseline)
        assert sum(valuations.values()) == 14
        chords = [chord(labels[i], labels[j]) for i, j in baseline[0]]
        centers.append(cross(chords[0], chords[1]))
        primes = sorted(set.union(*(prime_divisors(n) for n in valuations)))
        output.append({'omitted': omitted, 'standard_matching': baseline[0],
                       'nonzero_norms': dict(sorted(valuations.items())), 'extra_primes': primes})
    triangle = determinant(*centers[:3], multiply, subtract, add)
    assert norm(triangle) != 0
    return {'ok': True, 'degeneracy_primes': sorted(degeneracy_primes), 'deletions': output,
            'first_center_triangle': triangle, 'first_center_triangle_norm': norm(triangle)}


if __name__ == '__main__':
    print(json.dumps(run()))

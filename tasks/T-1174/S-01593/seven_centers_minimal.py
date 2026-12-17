"""Exact specialization certificate ruling out two positive deletions and seven centers."""

from collections import Counter
from itertools import combinations
import json


ONE, ZERO, I = (1, 0), (0, 0), (0, 1)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def neg(a):
    return -a[0], -a[1]


def sub(a, b):
    return add(a, neg(b))


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def bracket(a, b):
    return sub(mul(a[0], b[1]), mul(a[1], b[0]))


def cross(u, v):
    return (sub(mul(u[1], v[2]), mul(u[2], v[1])), sub(mul(u[2], v[0]), mul(u[0], v[2])),
            sub(mul(u[0], v[1]), mul(u[1], v[0])))


def chord(a, b):
    return (mul(a[1], b[1]), neg(add(mul(a[0], b[1]), mul(a[1], b[0]))), mul(a[0], b[0]))


def other_endpoint(center, point):
    x, y, z = center
    u, v = point
    return sub(mul(v, x), mul(u, y)), sub(mul(v, y), mul(u, z))


def candidate_positions(points):
    for deletion in range(6):
        labels = [i for i in range(6) if i != deletion]
        for partner in labels:
            a, b, c, d = [points[i] for i in labels if i != partner]
            for first, second in (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))):
                center = cross(chord(*first), chord(*second))
                candidate = other_endpoint(center, points[partner])
                assert candidate != (ZERO, ZERO)
                yield deletion, candidate


def prime_factors(n):
    k = 2
    while k * k <= n:
        if n % k == 0:
            yield k
            while n % k == 0:
                n //= k
        k += 1
    if n > 1:
        yield n


def exceptional_primes(points):
    parameters = [w for _, w in candidate_positions(points)] + list(points)
    exceptional = set()
    for u, v in combinations(parameters, 2):
        a, b = bracket(u, v)
        if a or b:
            exceptional.update(prime_factors(a * a + b * b))
    return sorted(exceptional)


def split_evaluation(p, r):
    if p == 0:
        return lambda u: u
    if r is None:
        return lambda u: (u[0] % p, u[1] % p)
    return lambda u: ((u[0] + r * u[1]) % p, 0)


def count_extensions(points, p=0, r=None):
    evaluate = split_evaluation(p, r)

    def equal(u, v):
        return evaluate(bracket(u, v)) == ZERO

    # Compare only directions outside the original six-set. Group all the
    # candidates by cross multiplication and preserve their deletion labels.
    classes = []
    for deletion, w in candidate_positions(points):
        assert any(evaluate(coordinate) != ZERO for coordinate in w)
        if any(equal(w, q) for q in points):
            continue
        for q, histogram in classes:
            if equal(w, q):
                histogram[deletion] += 1
                break
        else:
            classes.append((w, Counter({deletion: 1})))
    return {f'{total}:{positive}': multiplicity for (total, positive), multiplicity in
            sorted(Counter((sum(h.values()), len(h)) for _, h in classes).items())}


def certify_extension_case(t, base_budget):
    points = ((ZERO, ONE), (ONE, ZERO), (ONE, ONE), (ONE, neg(ONE)), (ONE, t), (ONE, neg(t)))
    exceptional = exceptional_primes(points)
    data = {'characteristic_zero': count_extensions(points), 'exceptional_primes': exceptional,
            'specializations': {}}
    for p in exceptional:
        if p in (2, 5) or (p == 3 and t == (3, 0)):
            # The six support labels collide, or the original budget is 10.
            continue
        roots = [r for r in range(p) if (r * r + 1) % p == 0] if t == I else []
        for r in roots or [None]:
            data['specializations'][str(p) + ('' if r is None else f'(i={r})')] = count_extensions(points, p, r)
    target = str(7 - base_budget)
    for histogram in (data['characteristic_zero'], *data['specializations'].values()):
        assert all(key.split(':', 1)[0] != target for key in histogram)
    return data


if __name__ == '__main__':
    four = certify_extension_case((3, 0), 4)
    six = certify_extension_case(I, 6)
    print(json.dumps({'ok': True, 'base_four': four, 'base_six': six}))

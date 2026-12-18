from fractions import Fraction
from itertools import product
from math import gcd, lcm


def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def add(a, b):
    return trim((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                for i in range(max(len(a), len(b))))


def negative(a):
    return tuple(-x for x in a)


def mul(a, b):
    if not a or not b:
        return ()
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return trim(result)


def div(a, b):
    quotient = [0] * max(0, len(a) - len(b) + 1)
    while a and len(a) >= len(b):
        q = Fraction(a[-1], b[-1])
        i = len(a) - len(b)
        quotient[i] = q
        a = add(a, (0,) * i + tuple(-q * x for x in b))
    return trim(quotient), a


def primitive(a):
    if not a:
        return ()
    common = lcm(*(Fraction(x).denominator for x in a))
    z = [int(x * common) for x in a]
    content = gcd(*z)
    if z[-1] < 0:
        content = -content
    return tuple(x // content for x in z)


def poly_gcd(a, b):
    while b:
        a, b = b, primitive(div(a, b)[1])
    return primitive(a)


def exact(a, b):
    q, remainder = div(a, b)
    assert not remainder and all(Fraction(x).denominator == 1 for x in q)
    return tuple(int(x) for x in q)


def strip(p, degeneracies):
    if p:
        while len(d := poly_gcd(p, degeneracies)) > 1:
            p = exact(p, d)
    return p


def cross(a, b):
    return tuple(add(mul(a[i], b[j]), negative(mul(a[j], b[i]))) for i, j in ((1, 2), (2, 0), (0, 1)))


def dot(a, b):
    terms = [mul(x, y) for x, y in zip(a, b)]
    return add(terms[0], add(terms[1], terms[2]))


def pairings(items):
    if not items:
        yield ()
        return
    first, *rest = items
    for index, partner in enumerate(rest):
        for remaining in pairings(rest[:index] + rest[index + 1 :]):
            yield ((first, partner), *remaining)


def determinants(points):
    def chord(a, b):
        if a is None:
            return (negative(b), (1,), ())
        if b is None:
            return (negative(a), (1,), ())
        return (mul(a, b), negative(add(a, b)), (1,))

    results = []
    for matching in pairings(range(6)):
        a, b, c = (chord(points[i], points[j]) for i, j in matching)
        results.append(dot(cross(a, b), c))
    return results


def resultant(a, b):
    m, n = len(a) - 1, len(b) - 1
    assert m >= 0 and n >= 0
    if m == 0:
        return a[0] ** n
    if n == 0:
        return b[0] ** m
    matrix = [[0] * i + list(reversed(a)) + [0] * (n - 1 - i) for i in range(n)]
    matrix += [[0] * i + list(reversed(b)) + [0] * (m - 1 - i) for i in range(m)]
    size = m + n
    sign = previous = 1
    for i in range(size - 1):
        swap = next((j for j in range(i, size) if matrix[j][i]), None)
        if swap is None:
            return 0
        if swap != i:
            matrix[i], matrix[swap] = matrix[swap], matrix[i]
            sign *= -1
        pivot = matrix[i][i]
        for j in range(i + 1, size):
            for k in range(i + 1, size):
                numerator = pivot * matrix[j][k] - matrix[j][i] * matrix[i][k]
                assert numerator % previous == 0
                matrix[j][k] = numerator // previous
        previous = pivot
    return sign * matrix[-1][-1]


def prime_factors(number):
    number = abs(number)
    factor = 2
    while factor * factor <= number:
        if number % factor == 0:
            yield factor
            while number % factor == 0:
                number //= factor
        factor = factor + 2 if factor > 2 else 3
    if number > 1:
        yield number


def analyze(a, b, c):
    d = mul(a, mul(b, c))
    for x, y in ((a, b), (a, c), (b, c)):
        d = mul(d, add(mul(x, x), negative(mul(y, y))))
    support = (a, negative(a), b, negative(b), c, negative(c), None)
    groups = [determinants(support[:i] + support[i + 1 :]) for i in (0, 2, 4, 6)]
    reduced = [sorted(set(strip(p, d) for p in group), key=lambda p:(len(p),p)) for group in groups]
    return support, d, groups, reduced


PARAMETERS = (((1, 0, 1), (0, 0, -2), (0, 2)), ((1, 3), (0, 1, 3), (0, 1, -1)))


if __name__ == '__main__':
    for basis in PARAMETERS:
        _, d, _, reduced = analyze(*basis)
        for r in reduced:
            print(r)
        primes = {p for group in reduced for r in group if r for p in prime_factors(gcd(*r))}
        common = set()
        print('content primes', sorted(primes))
        for p, q in product(reduced[1], reduced[2]):
            if not p or not q:
                print('identically zero at B or C')
                continue
            g = poly_gcd(p, q)
            if len(g) > 1:
                common.add(g)
                p, q = exact(p, g), exact(q, g)
            value = resultant(p, q)
            primes.update(prime_factors(value))
        print('common roots over Q', sorted(common))
        print('resultant primes', sorted(primes))

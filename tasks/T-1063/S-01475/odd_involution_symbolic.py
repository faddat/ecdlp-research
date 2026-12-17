"""Elimination for seven conic points with a marked involution in odd characteristic."""

from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, permutations
import json
from math import gcd, lcm


def trim(row):
    row = list(row)
    while row and row[-1] == 0:
        row.pop()
    return tuple(row)


def add(a, b):
    return trim((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                for i in range(max(len(a), len(b))))


def neg(a):
    return tuple(-x for x in a)


def sub(a, b):
    return add(a, neg(b))


def mul(a, b):
    if not a or not b:
        return ()
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return trim(result)


def scale(a, k):
    return trim(k * x for x in a)


def prod(polynomials):
    return reduce(mul, polynomials, (1,))


def rep_mod(a, p):
    return trim(x % p for x in a)


def divide(a, b, p=0):
    assert b
    q, remainder = [0] * max(0, len(a) - len(b) + 1), a
    inv_lead = pow(b[-1], -1, p) if p else 1 / Fraction(b[-1])
    while remainder and len(remainder) >= len(b):
        i = len(remainder) - len(b)
        coefficient = remainder[-1] * inv_lead
        if p:
            coefficient %= p
        q[i] = coefficient
        remainder = sub(remainder, (0,) * i + scale(b, coefficient))
        if p:
            remainder = rep_mod(remainder, p)
    return trim(q), remainder


def poly_gcd(a, b, p=0):
    if p:
        a, b = rep_mod(a, p), rep_mod(b, p)
    while b:
        a, b = b, divide(a, b, p)[1]
    if p:
        return rep_mod(scale(a, pow(a[-1], -1, p)), p) if a else ()
    return primitive(a)[0]


def primitive(a):
    if not a:
        return (), 0
    denominator = lcm(*(Fraction(x).denominator for x in a))
    a = tuple(int(denominator * x) for x in a)
    content = gcd(*a)
    if a[-1] < 0:
        content = -content
    return tuple(x // content for x in a), Fraction(content, denominator)


def saturate(a, forbidden, p=0):
    if p:
        a, forbidden = rep_mod(a, p), rep_mod(forbidden, p)
    if not forbidden:
        return (1,)
    while a:
        common = poly_gcd(a, forbidden, p)
        if len(common) == 1:
            break
        a, remainder = divide(a, common, p)
        assert not remainder
    return a


def int_det(matrix):
    m = [row[:] for row in matrix]
    previous, sign = 1, 1
    for k in range(len(m) - 1):
        pivot_row = next((i for i in range(k, len(m)) if m[i][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            m[k], m[pivot_row] = m[pivot_row], m[k]
            sign *= -1
        pivot = m[k][k]
        for i in range(k + 1, len(m)):
            for j in range(k + 1, len(m)):
                a = pivot * m[i][j] - m[i][k] * m[k][j]
                assert a % previous == 0
                m[i][j] = a // previous
            m[i][k] = 0
        previous = pivot
    return sign * m[-1][-1]


def resultant(a, b):
    if len(a) == 1:
        return a[0] ** (len(b) - 1)
    if len(b) == 1:
        return b[0] ** (len(a) - 1)
    a, b = tuple(reversed(a)), tuple(reversed(b))
    n, m = len(a) - 1, len(b) - 1
    matrix = [[0] * i + list(a) + [0] * (m - 1 - i) for i in range(m)]
    matrix.extend([0] * i + list(b) + [0] * (n - 1 - i) for i in range(n))
    return int_det(matrix)


def prime_divisors(n):
    n = abs(int(n))
    primes, q = set(), 2
    while q * q <= n:
        if n % q == 0:
            primes.add(q)
            while n % q == 0:
                n //= q
        q = 3 if q == 2 else q + 2
    if n > 1:
        primes.add(n)
    return primes


def matchings(items):
    if not items:
        yield ()
        return
    head, *rest = items
    for i, partner in enumerate(rest):
        for matching in matchings(rest[:i] + rest[i + 1:]):
            yield ((head, partner), *matching)


class PolynomialOps:
    add = staticmethod(add)
    sub = staticmethod(sub)
    mul = staticmethod(mul)
    neg = staticmethod(neg)
    scale = staticmethod(scale)


class QuadraticOps:
    def __init__(self, square):
        self.square = square

    def add(self, a, b):
        return add(a[0], b[0]), add(a[1], b[1])

    def sub(self, a, b):
        return sub(a[0], b[0]), sub(a[1], b[1])

    def mul(self, a, b):
        return (add(mul(a[0], b[0]), prod((self.square, a[1], b[1]))),
                add(mul(a[0], b[1]), mul(a[1], b[0])))

    def neg(self, a):
        return neg(a[0]), neg(a[1])

    def scale(self, a, k):
        return scale(a[0], k), scale(a[1], k)


def witnesses(ops, x, y, z):
    result = []
    for v, d in ((y, z), (ops.neg(y), z), (z, y), (ops.neg(z), y)):
        result.append(ops.add(ops.add(ops.mul(v, v), ops.scale(ops.mul(x, v), 2)), ops.mul(d, d)))
        for w in (d, ops.neg(d)):
            result.append(ops.sub(ops.mul(v, ops.sub(x, v)), ops.mul(w, ops.add(x, ops.scale(v, 3)))))
    return result


def extra_deleted_infinity(ops, x, y, z):
    vals = (x, ops.neg(x), y, ops.neg(y), z, ops.neg(z))
    out = []
    for matching in matchings(tuple(range(6))):
        if matching == ((0, 1), (2, 3), (4, 5)):
            continue
        sums = [ops.add(vals[i], vals[j]) for i, j in matching]
        products = [ops.mul(vals[i], vals[j]) for i, j in matching]
        positive = ops.add(ops.add(ops.mul(sums[0], products[1]), ops.mul(sums[1], products[2])),
                           ops.mul(sums[2], products[0]))
        negative = ops.add(ops.add(ops.mul(sums[0], products[2]), ops.mul(sums[1], products[0])),
                           ops.mul(sums[2], products[1]))
        out.append(ops.sub(positive, negative))
    return out


ONE, A = (1,), (0, 1)
GOOD, BAD = (-1, -1, 9, 1), (1, -1, -9, 1)


def invalid(a, b, d):
    return prod((a, b, d, sub(mul(a, a), mul(d, d)), sub(mul(b, b), mul(d, d)),
                 sub(mul(a, a), mul(b, b))))


def branch_type_ii():
    d, b = (1, 3), (0, 1, -1)
    a = mul(A, d)
    at_one = witnesses(PolynomialOps, d, a, b)
    assert not at_one[1]
    at_a = witnesses(PolynomialOps, a, d, b)
    at_b = witnesses(PolynomialOps, b, d, a)
    at_inf = extra_deleted_infinity(PolynomialOps, d, a, b)
    return [(v, at_a, at_b, at_one, at_inf, invalid(a, b, d)) for v in range(12)]


def branch_type_i():
    square = (0, -2, -1)
    ops = QuadraticOps(square)
    d, a, b = (ONE, ()), (A, ()), ((), ONE)
    at_one = witnesses(ops, d, a, b)
    assert at_one[0] == ((), ())
    at_a = witnesses(ops, a, d, b)
    at_b = witnesses(ops, b, d, a)
    at_inf = extra_deleted_infinity(ops, d, a, b)
    for v, (part, q) in enumerate(at_b):
        def substitute(row):
            return sub(mul(row[0], q), mul(row[1], part))
        norm = sub(mul(part, part), prod((square, q, q)))
        a_x, b_x, d_x = mul(A, q), neg(part), q
        yield (v, [substitute(f) for f in at_a], [substitute(f) for f in at_b],
               [substitute(f) for f in at_one], [substitute(f) for f in at_inf],
               invalid(a_x, b_x, d_x), norm)


def unwanted(tag, u, v, at_a, at_b, at_one, at_inf):
    return ([f for j, f in enumerate(at_a) if j != u] +
            [f for j, f in enumerate(at_b) if j != v] +
            [f for j, f in enumerate(at_one) if j != (0 if tag == 'I' else 1)] + at_inf)


def certify_exceptional_primes():
    primes = {2}
    for tag, rows in (('I', list(branch_type_i())), ('II', branch_type_ii())):
        for v, ia, ib, i1, ii, inad, *norm in rows:
            p_v = norm[0] if norm else ib[v]
            for u, p_u in enumerate(ia):
                controls = unwanted(tag, u, v, ia, ib, i1, ii)
                excluded = (inad, *controls) if tag == 'I' else (inad, GOOD, BAD, *controls)
                if any(not q for q in excluded):
                    continue
                f, fc = primitive(p_v)
                g, gc = primitive(p_u)
                primes.update(prime_divisors(fc))
                primes.update(prime_divisors(gc))
                for q in excluded:
                    f = primitive(saturate(f, q))[0]
                    g = primitive(saturate(g, q))[0]
                    if len(f) == 1 or len(g) == 1:
                        break
                common = poly_gcd(f, g)
                assert len(common) == 1, (tag, u, v, common)
                if len(f) > 1 and len(g) > 1:
                    n = resultant(f, g)
                    assert n
                    primes.update(prime_divisors(n))
    return sorted(primes)


def certify_generic_exceptional_primes():
    exceptions = {}
    for label, f, u, v in (('good', GOOD, 11, 4), ('bad', BAD, 10, 2)):
        _, ia, ib, i1, ii, inad = branch_type_ii()[v]
        assert not divide(ia[u], f)[1]
        assert not divide(ib[v], f)[1]
        candidates = set()
        for g in (inad, *unwanted('II', u, v, ia, ib, i1, ii)):
            n = resultant(f, g)
            assert n
            candidates.update(prime_divisors(n))
        exceptions[label] = sorted(candidates)
    return exceptions


def surviving_roots(p):
    result = []
    for tag, rows in (('I', list(branch_type_i())), ('II', branch_type_ii())):
        for v, ia, ib, i1, ii, excluded, *norm in rows:
            p_v = norm[0] if norm else ib[v]
            for u, p_u in enumerate(ia):
                f = poly_gcd(p_v, p_u, p)
                f = saturate(f, excluded, p)
                for polynomial in unwanted(tag, u, v, ia, ib, i1, ii):
                    f = saturate(f, polynomial, p)
                    if len(f) == 1:
                        break
                if len(f) > 1 or not f:
                    result.append((tag, u, v, f))
    return result


def matching_invariants(types):
    # Labels in order infinity, 1, -1, a, -a, b, -b.
    reflect = (0, 2, 1, 4, 3, 6, 5)

    def key(pairs):
        return tuple(sorted(tuple(sorted(pair)) for pair in pairs))

    match = {0: ((1, 2), (3, 4), (5, 6))}
    for (x, y, z), index in zip(((1, 3, 5), (3, 1, 5), (5, 1, 3)), types):
        choice, pattern = divmod(index, 3)
        v, d = ((y, z), (reflect[y], z), (z, y), (reflect[z], y))[choice]
        if pattern == 0:
            pairs = ((0, v), (reflect[x], reflect[v]), (d, reflect[d]))
        else:
            w = d if pattern == 1 else reflect[d]
            pairs = ((0, v), (reflect[x], w), (reflect[v], reflect[w]))
        match[x] = key(pairs)
        match[reflect[x]] = key((reflect[i], reflect[j]) for i, j in pairs)
    edges = Counter(pair for pairs in match.values() for pair in pairs)
    histogram = dict(Counter(edges.get(pair, 0) for pair in combinations(range(7), 2)))
    automorphisms = [g for g in permutations(range(7)) if all(
        key((g[i], g[j]) for i, j in pairs) == match[g[x]] for x, pairs in match.items())]
    assert all(g[0] == 0 for g in automorphisms) or len(automorphisms) == 42
    return {'multiplicities': histogram, 'abstract_aut_order': len(automorphisms)}


if __name__ == '__main__':
    primes = certify_exceptional_primes()
    generic_primes = certify_generic_exceptional_primes()
    assert primes == [2, 3, 13, 17]
    assert generic_primes == {'good': [2, 7], 'bad': [2, 7, 13]}
    check_primes = set(primes).union(*map(set, generic_primes.values()))
    surviving = {p: surviving_roots(p) for p in sorted(check_primes - {2})}
    assert surviving == {
        3: [('II', 10, 2, (1, 2, 0, 1)), ('II', 11, 4, (2, 2, 0, 1))],
        7: [],
        13: [('II', 11, 4, (12, 12, 9, 1))],
        17: [('I', 4, 6, (15, 1)), ('I', 10, 6, (5, 1)), ('I', 5, 9, (15, 1)),
             ('I', 7, 9, (5, 1)), ('II', 3, 0, (9, 1)), ('II', 10, 2, (1, 16, 8, 1)),
             ('II', 11, 4, (16, 16, 9, 1))],
    }
    invariants = {'good': matching_invariants((1, 11, 4)),
                  'bad': matching_invariants((1, 10, 2)),
                  'char17': matching_invariants((0, 4, 6))}
    assert invariants == {
        'good': {'multiplicities': {1: 21}, 'abstract_aut_order': 42},
        'bad': {'multiplicities': {0: 6, 1: 9, 2: 6}, 'abstract_aut_order': 6},
        'char17': {'multiplicities': {0: 6, 1: 11, 2: 2, 3: 2}, 'abstract_aut_order': 2},
    }
    print(json.dumps({"ok": True, "extra_family_primes_to_check": primes,
                      "possible_generic_failures": generic_primes, "surviving": surviving,
                      "matching_invariants": invariants}))

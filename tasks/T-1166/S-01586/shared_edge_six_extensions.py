"""Exact specializations of six-point supports with a shared matching edge."""

from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import gcd, lcm
import json


def trim(coefficients):
    out = list(coefficients)
    while out and not out[-1]:
        out.pop()
    return tuple(out)


def add(a, b):
    out = [0] * max(len(a), len(b))
    for i, value in enumerate(a):
        out[i] += value
    for i, value in enumerate(b):
        out[i] += value
    return trim(out)


def neg(a):
    return tuple(-x for x in a)


def sub(a, b):
    return add(a, neg(b))


def mul(a, b):
    if not a or not b:
        return ()
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return trim(out)


def divide(a, b):
    assert b
    q, remainder = [0] * max(0, len(a) - len(b) + 1), a
    while len(remainder) >= len(b):
        i = len(remainder) - len(b)
        coefficient = Fraction(remainder[-1], b[-1])
        q[i] = coefficient
        remainder = sub(remainder, (0,) * i + tuple(coefficient * y for y in b))
    return trim(q), remainder


def primitive(a):
    if not a:
        return ()
    denominator = lcm(*(Fraction(x).denominator for x in a))
    ints = tuple(int(denominator * x) for x in a)
    content = gcd(*ints)
    if ints[-1] < 0:
        content = -content
    return tuple(x // content for x in ints)


def poly_gcd(a, b):
    while b:
        a, b = b, divide(a, b)[1]
    return primitive(a)


def quotient(a, b):
    value, rest = divide(a, b)
    assert not rest
    return value


def radical(a):
    derivative = trim(i * x for i, x in enumerate(a) if i)
    return primitive(quotient(a, poly_gcd(a, derivative))) if a else ()


def scalar_pair(pair):
    shared = poly_gcd(*pair)
    assert shared
    left, right = (quotient(z, shared) for z in pair)
    coefficients = left + right
    primitive_coefficients = primitive(coefficients)
    return primitive_coefficients[:len(left)], primitive_coefficients[len(left):]


def bracket(a, b):
    return sub(mul(a[0], b[1]), mul(a[1], b[0]))


def cross(u, v):
    return (sub(mul(u[1], v[2]), mul(u[2], v[1])), sub(mul(u[2], v[0]), mul(u[0], v[2])),
            sub(mul(u[0], v[1]), mul(u[1], v[0])))


def chord(a, b):
    return mul(a[1], b[1]), neg(add(mul(a[0], b[1]), mul(a[1], b[0]))), mul(a[0], b[0])


def other_endpoint(center, point):
    x, y, z = center
    u, v = point
    return sub(mul(v, x), mul(u, y)), sub(mul(v, y), mul(u, z))


ZERO, ONE, T = (), (1,), (0, 1)
POINTS = ((ZERO, ONE), (ONE, ZERO), (ONE, ONE), (ONE, neg(ONE)), (ONE, T), (ONE, neg(T)))
FORBIDDEN = reduce(mul, (T, (-1, 0, 1), (1, 0, 1), (-9, 0, 1), (-1, 0, 9)), ONE)


def candidate_positions(normalize=True):
    candidates = []
    for deletion in range(6):
        for partner in range(6):
            if partner == deletion:
                continue
            a, b, c, d = [POINTS[i] for i in range(6) if i not in (deletion, partner)]
            for first, second in (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))):
                center = cross(chord(*first), chord(*second))
                position = other_endpoint(center, POINTS[partner])
                common = radical(poly_gcd(*position))
                assert common and not divide(FORBIDDEN, common)[1]
                candidates.append((deletion, scalar_pair(position) if normalize else position))
    assert len(candidates) == 90
    return tuple(candidates)


def collision_atoms(candidates):
    """Split the valid exceptional directions into disjoint root atoms over Q."""
    values = tuple(dict.fromkeys((*POINTS, *(w for _, w in candidates))))
    polynomials = {radical(bracket(a, b)) for a, b in combinations(values, 2)} - {()}
    remaining = set()
    for f in polynomials:
        g = quotient(f, poly_gcd(f, FORBIDDEN))
        if len(g) > 1:
            remaining.add(primitive(g))
    atoms = []
    for f in sorted(remaining):
        update = []
        for g in atoms:
            h = poly_gcd(f, g)
            if len(h) == 1:
                update.append(g)
            else:
                update.append(h)
                if len(h) < len(g):
                    update.append(primitive(quotient(g, h)))
                f = primitive(quotient(f, h))
        if len(f) > 1:
            update.append(f)
        atoms = update
    for g in atoms:
        assert all(poly_gcd(f, g) in (ONE, g) for f in remaining)
    return tuple(sorted(atoms))


def extension_profiles(candidates, atom=None):
    def equal(u, v):
        comparison = bracket(u, v)
        return not (divide(comparison, atom)[1] if atom else comparison)

    groups = []
    for deletion, w in candidates:
        if any(equal(w, q) for q in POINTS):
            continue
        for q, occurrences in groups:
            if equal(w, q):
                occurrences[deletion] += 1
                break
        else:
            groups.append((w, Counter({deletion: 1})))
    profiles = Counter(tuple(sorted([2, *(occurrences.get(i, 0) for i in range(6))]))
                       for _, occurrences in groups)
    examples = [(w, [occurrences.get(i, 0) for i in range(6)]) for w, occurrences in groups
                if sum(occurrences.values()) == 5]
    return {','.join(map(str, k)): v for k, v in sorted(profiles.items())}, examples


def census():
    candidates = candidate_positions()
    atoms = collision_atoms(candidates)
    generic_profiles, generic_seven = extension_profiles(candidates)
    exceptional_profiles = []
    exceptional_seven = []
    for atom in atoms:
        profiles, seven = extension_profiles(candidates, atom)
        if profiles != generic_profiles:
            exceptional_profiles.append((atom, profiles))
        if seven:
            exceptional_seven.append((atom, seven))
    return {'ok': True, 'generic': generic_profiles, 'generic_seven': generic_seven,
            'collision_atoms': atoms, 'exceptional_profiles': exceptional_profiles,
            'exceptional_seven': exceptional_seven}


if __name__ == '__main__':
    print(json.dumps(census(), separators=(',', ':')))

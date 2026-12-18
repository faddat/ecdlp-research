"""Exhaustive checks on synthetic j=0 curves using all six diagonal twists."""

import json
from math import gcd, prod


def points(p, c):
    return [None] + [(x, y) for x in range(p) for y in range(p)
                     if (y*y - x*x*x - c) % p == 0]


def add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    slope = (3*x*x * pow(2*y, -1, p) if x == u
             else (v-y) * pow(u-x, -1, p)) % p
    z = (slope*slope - x - u) % p
    return z, (slope*(x-z) - y) % p


def representatives(p, d):
    table = {}
    for a in range(1, p):
        table.setdefault(pow(a, (p-1)//d, p), a)
    assert len(table) == d
    return table.values()


def test(p, b):
    ms = range(1, 16)
    maps = {m: {} for m in ms}
    sizes = []
    for a in representatives(p, 3):
        for d in representatives(p, 2):
            scale = pow(d, 3, p)*pow(a, -2, p) % p
            c = b * pow(scale, -1, p) % p
            curve = points(p, c)
            sizes.append(len(curve))

            def quotient(P):
                return p if P is None else scale*pow(P[0], 3, p) % p

            for P in curve:
                t = quotient(P)
                Q = None
                for m in ms:
                    Q = add(P, Q, p)
                    v = quotient(Q)
                    assert maps[m].setdefault(t, v) == v
    n1 = len(points(p, b))
    trace = p+1-n1
    n6 = (p**3+1)**2-(trace**3-3*p*trace)**2
    assert prod(sizes) == n6
    success = 0
    difference = None
    for m, f in maps.items():
        assert set(f) == set(range(p+1))
        permutes = len(set(f.values())) == p+1
        assert permutes == (gcd(m, n6) == 1)
        if m == 2:
            for t, v in f.items():
                if t in (p, -b % p):
                    assert v == p
                else:
                    assert v == t*pow(t-8*b, 3, p)*pow(4*(t+b), -3, p) % p
        success += permutes
        if not permutes:
            assert any(t != p and v == p for t, v in f.items())
            if difference is None and gcd(m, n1) == 1 and m >= 5:
                difference = [m, next(t for t, v in sorted(f.items()) if t != p and v == p)]
    return success, dict(p=p, b=b, n1=n1, twist_sizes=sizes, n6=n6,
                         permutation_m=[m for m,f in maps.items() if len(set(f.values())) == p+1],
                         liftable_vs_full_witness=difference)


def main():
    cases = 0
    successes = 0
    examples = []
    for p in (7, 13, 19, 31):
        for b in range(1, p):
            success, case = test(p, b)
            cases += 1
            successes += success
            if (p,b) in {(7,3), (13,2), (19,3), (31,1)}:
                examples.append(case)
    print(json.dumps(dict(ok=True, curves=cases, maps=15*cases, permutations=successes,
                          nonpermutations=15*cases-successes, examples=examples)))


if __name__ == "__main__":
    main()

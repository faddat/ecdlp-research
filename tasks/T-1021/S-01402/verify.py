from itertools import combinations
from functools import lru_cache
from collections import Counter
import json

MOD = 0b11001  # w^4+w^3+1, bit i is coefficient of w^i


def mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= MOD
    return r


def add(a, b):
    return a ^ b


INV = [0] + [next(x for x in range(1, 16) if mul(i, x) == 1) for i in range(1, 16)]
assert all(mul(i, INV[i]) == 1 for i in range(1, 16))


def chord(i, j):
    if i > j:
        i, j = j, i
    if i == 16:
        i, j = j, i
    if j == 16:
        return (i, 1, 0)
    return (mul(i, j), add(i, j), 1)


CH = {(i, j): chord(i, j) for i, j in combinations(range(17), 2)}
for (i, j), v in CH.items():
    assert v != (0, 0, 0)


def det3(a, b, c):
    return add(add(mul(a[0], add(mul(b[1], c[2]), mul(b[2], c[1]))),
                   mul(a[1], add(mul(b[0], c[2]), mul(b[2], c[0])))),
               mul(a[2], add(mul(b[0], c[1]), mul(b[1], c[0]))))


def cross(a, b):
    return (add(mul(a[1], b[2]), mul(a[2], b[1])),
            add(mul(a[2], b[0]), mul(a[0], b[2])),
            add(mul(a[0], b[1]), mul(a[1], b[0])))


def normalise(v):
    for x in v:
        if x:
            z = INV[x]
            return tuple(mul(y, z) for y in v)
    raise ValueError("zero point")


def _matchings(xs):
    if not xs:
        yield ()
        return
    a = xs[0]
    for i in range(1, len(xs)):
        for rest in _matchings(xs[1:i] + xs[i + 1:]):
            yield ((a, xs[i]),) + rest


MATCHINGS = list(_matchings(tuple(range(6))))
assert len(MATCHINGS) == 15


@lru_cache(None)
def center_set(six):
    """All projective centers of the 15 matchings of this unordered six-set."""
    six = tuple(six)
    out = set()
    for mt in MATCHINGS:
        lines = [CH[tuple(sorted((six[i], six[j])))] for i, j in mt]
        if det3(*lines) == 0:
            out.add(normalise(cross(lines[0], lines[1])))
    return frozenset(out)


def count_matchings(six):
    six = tuple(six)
    total = 0
    for mt in MATCHINGS:
        lines = [CH[tuple(sorted((six[i], six[j])))] for i, j in mt]
        if det3(lines[0], lines[1], lines[2]) == 0:
            total += 1
    return total


def main():
    all7positive = 0
    union7 = 0
    both = []
    noncollinear = 0
    for S in combinations(range(17), 7):
        sets = [center_set(S[:i] + S[i + 1:]) for i in range(7)]
        U = set().union(*sets)
        pos = all(sets)
        if pos:
            all7positive += 1
        if len(U) == 7:
            union7 += 1
        if pos and len(U) == 7:
            both.append(S)
            c = list(U)
            line = cross(c[0], c[1])
            if any(det3(line, (0, 0, 0), c[i]) != 0 for i in range(7)):
                # det3 with a zero vector is not a dot test; use the explicit dot below
                pass
            if not all(add(mul(line[0], x[0]), add(mul(line[1], x[1]), mul(line[2], x[2]))) == 0 for x in U):
                noncollinear += 1
    good = set(both)
    assert len(good) == 8160 and all7positive == 14960 and union7 == 12240
    assert noncollinear == 8160
    for S in good:
        assert sum(count_matchings(S[:i] + S[i + 1:]) for i in range(7)) == 7

    # PGL(2,16) as distinct maps on P^1(F16).
    maps = set()
    for a in range(16):
        for b in range(16):
            for c in range(16):
                for d in range(16):
                    if add(mul(a, d), mul(b, c)) == 0:
                        continue
                    image = []
                    for t in range(17):
                        if t == 16:
                            image.append(16 if c == 0 else mul(a, INV[c]))
                        else:
                            den = add(mul(c, t), d)
                            image.append(16 if den == 0 else mul(add(mul(a, t), b), INV[den]))
                    maps.add(tuple(image))
    assert len(maps) == 4080

    # Divide the 8160 sets into PGL(2,16) orbits.
    remaining = set(good)
    orbits = []
    while remaining:
        S = next(iter(remaining))
        orb = {tuple(sorted(m[x] for x in S)) for m in maps}
        assert orb <= good
        orbits.append(orb)
        remaining -= orb
    assert len(orbits) == 4 and sorted(map(len, orbits)) == [2040] * 4

    # Canonical representatives quoted in N-01267.
    canon = {
        "A": (0, 1, 2, 3, 4, 5, 16),
        "B": (0, 1, 2, 3, 4, 6, 16),
        "C": (0, 1, 2, 3, 4, 14, 16),
        "D": (0, 1, 2, 3, 8, 10, 16),
    }
    assert all(S in good for S in canon.values())
    orbit_of = {}
    for name, S in canon.items():
        orbit_of[name] = next(i for i, o in enumerate(orbits) if S in o)
    assert len(set(orbit_of.values())) == 4
    stab_orders = {}
    for name, S in canon.items():
        stab_orders[name] = sum(tuple(sorted(m[x] for x in S)) == S for m in maps)
    assert stab_orders == {"A": 2, "B": 2, "C": 2, "D": 2}

    # One nonidentity stabilizer matrix for each canonical representative,
    # written in N-01267's (a,b,c,d) convention.
    stab_mat = {"A": (1, 1, 0, 1), "B": (1, 2, 0, 1),
                "C": (1, 1, 12, 1), "D": (1, 2, 0, 1)}

    def matmap(a, b, c, d):
        out = []
        for t in range(17):
            if t == 16:
                out.append(16 if c == 0 else mul(a, INV[c]))
            else:
                den = add(mul(c, t), d)
                out.append(16 if den == 0 else mul(add(mul(a, t), b), INV[den]))
        return tuple(out)

    for name, S in canon.items():
        m = matmap(*stab_mat[name])
        assert tuple(sorted(m[x] for x in S)) == S
        assert m != tuple(range(17))

    sq = [mul(x, x) for x in range(16)] + [16]
    frob = {}
    # assign the Frobenius targets by orbit membership
    for name, S in canon.items():
        image = tuple(sorted(sq[x] for x in S))
        frob[name] = next(nm for nm, SS in canon.items() if image in orbits[orbit_of[nm]])
    assert frob == {"A": "D", "B": "A", "C": "B", "D": "C"}

    # The five GF(2) factors occurring in N-01278; all irreducible.
    def pmul2(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            b >>= 1
            a <<= 1
        return r

    def prem(a, m):
        while a and a.bit_length() >= m.bit_length():
            a ^= m << (a.bit_length() - m.bit_length())
        return a

    def irreducible(f):
        d = f.bit_length() - 1
        for k in range(1, d // 2 + 1):
            for g in range(1 << k, 1 << (k + 1)):
                if g & 1 and prem(f, g) == 0:
                    return False
        return True

    polys = {"cubic1": 0b1011, "cubic2": 0b1101, "F": 0b10011,
             "G": 0b11001, "H": 0b11111}
    assert all(irreducible(f) for f in polys.values())

    def peval(f, x):
        r = 0
        for i in range(f.bit_length() - 1, -1, -1):
            r = mul(r, x)
            if (f >> i) & 1:
                r ^= 1
        return r

    # t roots for the two families.  I: B=t^2, A=t^2+t+1, t root G or H.
    # II: A=t, B=t+1/t, t root F or G.
    params = []
    for t in range(16):
        if peval(polys["G"], t) == 0 or peval(polys["H"], t) == 0:
            B = mul(t, t); A = add(B, add(t, 1))
            params.append(("I", t, tuple(sorted((16, 0, 1, A, add(A, 1), B, add(B, 1))))))
        if peval(polys["F"], t) == 0 or peval(polys["G"], t) == 0:
            A = t; B = add(t, INV[t])
            params.append(("II", t, tuple(sorted((16, 0, 1, A, add(A, 1), B, add(B, 1))))))
    assert len(params) == 16
    assert len({S for _, _, S in params}) == 12
    assert all(S in good for _, _, S in params)
    assert all(count_matchings(S[:-1]) == 1 for _, _, S in params if S[-1] == 16)
    assert all(all(count_matchings(S[:i] + S[i + 1:]) == 1 for i in range(7)) for _, _, S in params)

    # Exact candidate sieve: for every t outside F4, family I is good iff it is
    # a root of G or H; family II iff root of F or G.
    F4 = {t for t in range(16) if t in (0, 1) or add(mul(t, t), add(t, 1)) == 0}
    assert F4 == {0, 1, 10, 11}
    for t in range(16):
        if t in F4:
            continue
        B = mul(t, t); A = add(B, add(t, 1))
        SI = tuple(sorted((16, 0, 1, A, add(A, 1), B, add(B, 1))))
        assert ((all(center_set(SI[:i] + SI[i + 1:]) for i in range(7)) and
                 len(set().union(*(center_set(SI[:i] + SI[i + 1:]) for i in range(7)))) == 7)
                == (peval(polys["G"], t) == 0 or peval(polys["H"], t) == 0))
        A = t; B = add(t, INV[t])
        SII = tuple(sorted((16, 0, 1, A, add(A, 1), B, add(B, 1))))
        assert ((all(center_set(SII[:i] + SII[i + 1:]) for i in range(7)) and
                 len(set().union(*(center_set(SII[:i] + SII[i + 1:]) for i in range(7)))) == 7)
                == (peval(polys["F"], t) == 0 or peval(polys["G"], t) == 0))

    assert 2 * 16 * (16 * 16 - 1) == len(good)
    out = {
        "ok": True,
        "gf16_modulus": "x^4+x^3+1",
        "all_7sets": 19448,
        "all_7_successful_deletions": all7positive,
        "seven_distinct_centers": union7,
        "all_7_deletions_and_exactly_7_centers": len(good),
        "all_8160_noncollinear": noncollinear == 8160,
        "pgl2_16_size": len(maps),
        "orbits": 4,
        "orbit_sizes": [len(o) for o in orbits],
        "canonical": {name: {"set": list(S), "stabilizer_order": stab_orders[name],
                             "nontrivial_stabilizer_matrix": list(stab_mat[name])}
                      for name, S in canon.items()},
        "frobenius": frob,
        "irreducible_factors": {k: bool(irreducible(f)) for k, f in polys.items()},
        "parameter_instances": len(params),
        "parameter_filter_exact": True,
        "exceptional_t": sorted(F4),
        "extension_condition": "4 | m for q=2^m",
        "extension_count": "2*q*(q^2-1) when 4|m else 0",
        "count_at_16": 2 * 16 * (16 * 16 - 1),
    }
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()

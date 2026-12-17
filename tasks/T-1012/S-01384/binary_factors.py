#!/usr/bin/env python3
"""Binary three-dimensional spaces on a conic. Exact symbolic verification."""
import argparse
import json
from collections import Counter
from itertools import combinations
from math import gcd


def add_poly(left, right):
    return left ^ right


def times_poly(left, right):
    result = 0
    while right:
        if right & 1:
            result ^= left
        left <<= 1
        right >>= 1
    return result


def quotient_remainder(dividend, divisor):
    if not divisor:
        raise ZeroDivisionError
    quotient = 0
    while dividend and dividend.bit_length() >= divisor.bit_length():
        shift = dividend.bit_length() - divisor.bit_length()
        quotient |= 1 << shift
        dividend ^= divisor << shift
    return quotient, dividend


def factors(poly):
    """Monic trial division, testing all smaller degrees before larger ones."""
    if not poly:
        raise ValueError("the zero polynomial has no factorization")
    result = Counter()
    divisor = 2
    while 2 * (divisor.bit_length() - 1) <= poly.bit_length() - 1:
        quotient, remainder = quotient_remainder(poly, divisor)
        if remainder:
            divisor += 1
        else:
            result[divisor] += 1
            poly = quotient
    if poly != 1:
        result[poly] += 1
    return result


# A multivariate polynomial over F2 is a set of monomial exponent triples.
def xor_monomials(left, right):
    return left ^ right


def multiply_monomials(left, right):
    result = set()
    for a in left:
        for b in right:
            result.symmetric_difference_update([tuple(i + j for i, j in zip(a, b))])
    return frozenset(result)


def label_values(basis, zero, add):
    values = [zero]
    for v in basis:
        values += [add(x, v) for x in values]
    return values


def matchings(labels):
    if not labels:
        yield ()
        return
    for i, partner in enumerate(labels[1:], 1):
        for other in matchings(labels[1:i] + labels[i+1:]):
            yield ((labels[0], partner),) + other


def chord_det(edges, values, add, multiply):
    rows = [(add(values[a], values[b]), multiply(values[a], values[b])) for a, b in edges]
    (s, p), (t, q), (u, r) = rows
    return add(multiply(add(s, t), add(p, r)), multiply(add(s, u), add(p, q)))


def transversals(y):
    # All unordered triples of other nonzero labels whose sum is the deletion.
    return [abc for abc in combinations([a for a in range(1, 8) if a != y], 3)
            if abc[0] ^ abc[1] ^ abc[2] == y]


def cubic(abc, y, values, add, mul):
    a, b, c = (values[i] for i in abc)
    x = values[y]
    return add(mul(mul(a, b), c), mul(mul(x, x), x))


def verify_symbolic():
    x, a, b = [frozenset({mon}) for mon in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]
    v = label_values([x, a, b], frozenset(), xor_monomials)
    mul = multiply_monomials
    for y in range(1, 8):
        candidates = [cubic(abc, y, v, xor_monomials, mul) for abc in transversals(y)]
        assert len(set(candidates)) == 4
        seen = Counter()
        forced = parallel = triangle = 0
        for match in matchings(tuple(i for i in range(1, 8) if i != y)):
            d = chord_det(match, v, xor_monomials, mul)
            directions = [i ^ j for i, j in match]
            if len(set(directions)) == 1:
                assert directions == [y] * 3 and not d
                forced += 1
            elif len(set(directions)) == 2:
                repeated = next(k for k in directions if directions.count(k) == 2)
                single = next(k for k in directions if directions.count(k) == 1)
                edge1, edge2 = [e for e in match if e[0] ^ e[1] == repeated]
                # For distinct equal-sum pairs (a,b), (c,d), ab+cd=(a+c)(b+c).
                expected = mul(v[repeated ^ single],
                               mul(v[edge1[0] ^ edge2[0]], v[edge1[1] ^ edge2[0]]))
                assert d == expected and expected
                parallel += 1
            else:
                assert d in candidates
                seen[d] += 1
                triangle += 1
        assert (forced, parallel, triangle) == (1, 6, 8)
        assert sorted(seen.values()) == [2] * 4
    d = cubic((2, 4, 7), 1, v, xor_monomials, mul)
    for abc, mask in zip(transversals(1), (0, 2, 4, 7)):
        delta = cubic(abc, 1, v, xor_monomials, mul) ^ d
        assert delta == mul(x, mul(v[mask], v[mask]))

    # Substitution x=1, a=1+u, b=1+t*u in the distinguished cubic.
    one = frozenset({(0, 0, 0)})
    u, t = a, b
    a1, b1 = one ^ u, one ^ mul(t, u)
    lhs = mul(mul(a1, b1), a1 ^ b1 ^ one) ^ one
    tt1 = mul(t, t ^ one)
    rhs = mul(mul(u, u), tt1 ^ one ^ mul(tt1, u))
    assert lhs == rhs


def specialized():
    t = 0b10
    s = t ^ times_poly(t, t)
    v = label_values([s, 1, times_poly(t, times_poly(t, t))], 0, add_poly)
    assert times_poly(t, v[2] ^ v[1]) == v[4] ^ v[1]
    forbidden = {0b10, 0b11, 0b111}
    assert set().union(*(set(factors(f)) for f in v[1:])) == forbidden
    table, further_masks = {}, {}
    for y in range(1, 8):
        rows = []
        for abc in transversals(y):
            d = cubic(abc, y, v, add_poly, times_poly)
            factorization = factors(d) if d else None
            if factorization is None:
                assert (y, abc) == (1, (2, 4, 7))
            else:
                product = 1
                for f, exp in factorization.items():
                    for _ in range(exp):
                        product = times_poly(product, f)
                    if f not in forbidden:
                        assert exp == 2 and y > 1
                        assert y not in further_masks.get(f, set())
                        further_masks.setdefault(f, set()).add(y)
                assert product == d
            rows.append({"triple": abc, "polynomial": bin(d),
                         "factorization": None if factorization is None else
                         {bin(f): exp for f, exp in sorted(factorization.items())}})
        table[y] = rows
    assert further_masks == {0b1011: set(range(2, 8)), 0b1101: set(range(2, 8)),
                             0b10011: {2}, 0b11001: {4}, 0b11111: {7}}
    return table


def distribution(m):
    if m < 1:
        raise ValueError("the extension degree must be positive")
    q = 2 ** m
    valid_t = q - 2 ** gcd(2, m)
    assert valid_t % 6 == 0
    all_spaces = (q - 1) * (q - 2) * (q - 4) // 168
    n7 = (q - 1) // 7 if m % 3 == 0 else 0
    n2 = q - 1 if m % 4 == 0 else 0
    n1 = (q - 1) * (valid_t // 6) - 7 * n7 - 2 * n2
    n0 = all_spaces - n1 - n2 - n7
    assert min(n0, n1, n2, n7) >= 0 and n0 % (q - 1) == 0
    return {"m": m, "q": q, "spaces": all_spaces, "N0": n0, "N1": n1,
            "N2": n2, "N7": n7, "N0_projective_orbits": n0 // (q - 1),
            "N0_projective_images": n0 * q * (q + 1)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("degrees", type=int, nargs="*", default=[3, 4, 5, 6, 12])
    parser.add_argument("--table", action="store_true", help="print all 28 exact factorizations")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("run without -O to enable all symbolic checks")
    verify_symbolic()
    table = specialized()
    sample = distribution(6)
    assert [sample[k] for k in ("N0", "N1", "N2", "N7")] == [819, 567, 0, 9]
    assert sample["N0_projective_images"] == 3407040
    out = {"symbolic_determinants": 105, "specialized_cubics": 28,
           "distributions": [distribution(m) for m in args.degrees]}
    if args.table:
        out["factors_by_deletion_mask"] = table
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()

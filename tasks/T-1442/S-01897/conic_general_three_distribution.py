"""Second-order distribution of three-chord centers for fixed conic supports."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from math import comb, prod


PAIRINGS = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
ORDINARY_TWO_WEIGHTS = (
    Fraction(3, 2), Fraction(2), Fraction(25, 24),
    Fraction(25, 128), Fraction(1, 64), Fraction(1, 2304),
)


def falling(n, k):
    return prod(range(n - k + 1, n + 1)) if n >= k else 0


def coefficients(n, binary):
    """Return dictionaries indexed by R for the constant, q^-1 and q^-2 terms."""
    if n < 0:
        raise ValueError("use a nonnegative support size")
    f6, f7, f8 = (falling(n, j) for j in (6, 7, 8))
    ordinary = sum(weight * falling(n, 6 + k)
                   for k, weight in enumerate(ORDINARY_TWO_WEIGHTS, 1))
    two = ordinary / 2 + Fraction(f8, 32) + Fraction((not binary) * f6, 16)
    three = Fraction(f6, 36) + Fraction(f8 + (not binary) * f7, 24)
    seven = Fraction(binary * f7, 168)
    first, second = Fraction(f6, 48), Fraction(f6, 16) - Fraction(f8, 128)
    high = {r: v for r, v in ((2, two), (3, three), (7, seven)) if v}
    one = second - sum(r * v for r, v in high.items())
    zero = -one - sum(high.values())
    return {0: Fraction(1)}, {0: -first, 1: first}, {0: zero, 1: one, **high}


def exact_framed_distribution(q, n):
    """Independent projective-plane census, normalized at three labels."""
    from t1000_centers import Field
    if not 3 <= n <= q + 1:
        raise ValueError("use 3 <= support size <= q+1")
    if n < 6:
        return {0: comb(q + 1, n)}
    field = Field(q)
    mul, sub, neg, add = field.mul, field.sub, field.negative, field.add
    lines = {
        (a, b): ((neg[a], 1, 0) if b == q else (mul[a][b], neg[add[a][b]], 1))
        for a, b in combinations(range(q + 1), 2)
    }

    def center(one, two):
        x, y, z = (sub[mul[one[(i + 1) % 3]][two[(i + 2) % 3]]]
                      [mul[one[(i + 2) % 3]][two[(i + 1) % 3]]] for i in range(3))
        scale = field.inv[x or y or z]
        return (mul[scale][x] * q + mul[scale][y]) * q + mul[scale][z]

    quadruples = {
        quad: tuple(center(lines[quad[i], quad[j]], lines[quad[k], quad[l]])
                    for (i, j), (k, l) in PAIRINGS)
        for quad in combinations(range(q + 1), 4)
    }
    all_counts = Counter()
    for middle in combinations(range(2, q), n - 3):
        labels = (0, 1, *middle, q)
        chord_pairs = Counter()
        for quad in combinations(labels, 4):
            chord_pairs.update(quadruples[quad])
        all_counts[sum(incidence >= 3 for incidence in chord_pairs.values())] += 1
    result = {}
    group = q * (q * q - 1)
    for count, ways in sorted(all_counts.items()):
        raw, remainder = divmod(ways * group, falling(n, 3))
        assert not remainder
        result[count] = raw
    assert sum(result.values()) == comb(q + 1, n)
    return result


def verify(extended=False):
    from conic_general_center_moments import moment_totals
    from conic_moment_direct_oracle import PlaneChordOracle
    from conic_small_order_profiles import certificate
    from conic_two_matching_cores import census
    from general_moment_asymptotic import leading

    big = census()
    assert big["number_of_cores"] == 20
    assert not big["possible_exceptional_primes"]
    assert tuple(Fraction(v) for v in big["leading_pair_weights"][2].values()) == ORDINARY_TWO_WEIGHTS
    assert big["leading_pair_weights"][3] == {2: "1/4"}
    small = certificate()
    assert [small[key]["center_count"] for key in ("odd_square_and_run", "binary_square_and_run",
                                                 "odd_square_and_two_edges", "binary_square_and_two_edges")] == [3, 7, 2, 2]
    assert coefficients(7, False)[2] == {0: 4480, 1: -8925, 2: 4095, 3: 350}
    assert coefficients(7, True)[2] == {0: 3925, 1: -7875, 2: 3780, 3: 140, 7: 30}
    for q in (65536, 65537):
        for n in range(6, 14):
            second = coefficients(n, q % 2 == 0)[2]
            assert leading(q, n, 3) == (-2, sum(r * (r - 1) * v for r, v in second.items()))
    fields = (8, 9, 13, 16, 23, 32) if extended else (8, 9, 13, 16, 23)
    checks = 0
    for q in fields:
        for n in (7, 8, 9):
            if n > q + 1:
                continue
            counts = exact_framed_distribution(q, n)
            nsets, first, _, second = moment_totals(q, [n])[n]
            assert nsets == sum(counts.values())
            assert first == sum(k * v for k, v in counts.items())
            assert second == sum(k * (k - 1) * v for k, v in counts.items())
            if q <= 9:
                oracle = PlaneChordOracle(q)
                assert counts == Counter(sum(oracle.histogram(support)[3:])
                                         for support in oracle.supports(n))
            checks += 1
    return {"ok": True, "cores": 20, "finite_field_checks": checks,
            "n8_odd_two": int(coefficients(8, False)[2][2]),
            "n8_even_seven": int(coefficients(8, True)[2][7])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=int)
    parser.add_argument("--size", type=int)
    parser.add_argument("--extended", action="store_true")
    args = parser.parse_args()
    if args.size is None:
        if args.field is not None:
            parser.error("--field requires --size")
        print(json.dumps(verify(args.extended), sort_keys=True))
    elif args.field is not None:
        print(json.dumps(exact_framed_distribution(args.field, args.size), sort_keys=True))
    else:
        odd, binary = (coefficients(args.size, parity) for parity in (False, True))
        print(json.dumps({"odd": odd, "binary": binary}, default=str, sort_keys=True))


if __name__ == "__main__":
    main()

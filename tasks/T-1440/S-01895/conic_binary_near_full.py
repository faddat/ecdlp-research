"""Maximal chord-center counts on binary conic supports missing up to six points."""

import argparse
from collections import Counter, defaultdict
from functools import cache, reduce
from itertools import combinations
import json
from math import comb

from conic_binary_divisors import binary_terms, factors
from conic_general_center_moments import joint_polynomial, pair_graphs
from conic_profile_root_census import chart_census, evaluate_first, finite_field
from conic_six_distribution import distribution as six_distribution
from max_one_binary_four import resultant, scalar_gcd, to_coefficients
from seven_centers_three_chart_binary import poly_factors
from shared_edge_modular import Extension, Poly, Prime
from two_matching_generic import add, matchings, mul, neg, sub


@cache
def sextet_chart():
    zero = {}
    one = {(0, 0): 1}
    a = {(1, 0): 1}
    b = {(0, 1): 1}
    points = ((one, zero), (zero, one), (one, one), (a, one), (add(a, one), one), (b, one))

    def bracket(i, j):
        x, y = points[i]
        u, v = points[j]
        return sub(mul(x, v), mul(y, u))

    chords = {}
    for i, j in combinations(range(6), 2):
        x, y = points[i]
        u, v = points[j]
        chords[i, j] = (mul(x, u), neg(add(mul(x, v), mul(y, u))), mul(y, v))
    centers = []
    for partition in matchings(tuple(range(6))):
        c, d, e = (chords[edge] for edge in partition)
        centers.append(add(*(mul(c[k], sub(mul(d[(k + 1) % 3], e[(k + 2) % 3]),
                                               mul(d[(k + 2) % 3], e[(k + 1) % 3])))
                             for k in range(3))))
    exceptional = []
    for fixed, omitted in ((i, j) for i in range(6) for j in range(6) if i != j):
        four = [i for i in range(6) if i not in (fixed, omitted)]
        terms = [
            reduce(mul, (bracket(fixed, y) for y in four if y != x), bracket(omitted, x))
            for x in four
        ]
        exceptional.append(add(*terms))
    return tuple(bracket(i, j) for i, j in combinations(range(6), 2)), (
        tuple(centers), tuple(exceptional), (), (), (), (), (),
    )


def encoded_rows(exponents):
    row = [0] * (1 + max(j for _, j in exponents))
    for i, j in exponents:
        row[j] ^= 1 << i
    return tuple(row)


@cache
def chart_divisor_data():
    brackets, tests = sextet_chart()
    forbidden = set().union(*(factors(binary_terms(p)) for p in brackets))
    baseline = [0, 0]
    allowed = defaultdict(lambda: [0, 0])
    for i in range(2):
        for test in tests[i]:
            terms = binary_terms(test)
            if not terms:
                baseline[i] += 1
            for f in factors(terms) - forbidden:
                allowed[f][i] += 1
    vertical = set()
    horizontal = set()
    profiles = Counter()
    for f in forbidden | allowed.keys():
        row = encoded_rows(f)
        if len(row) == 1:
            vertical.add(row[0])
            continue
        horizontal.add(row)
        assert ((len(row) == 2 and scalar_gcd(*row) == 1)
                or (len(row) == 3 and row[1:] == (0, 1)))
        if f in allowed:
            profiles[tuple(a + b for a, b in zip(baseline, allowed[f]))] += 1

    exceptional = vertical | {f[-1] for f in horizontal}
    exceptional.update(resultant(f, g) for f, g in combinations(sorted(horizontal), 2))
    assert 0 not in exceptional and len(horizontal) == 24
    exceptional_factors = tuple(sorted(set().union(*(poly_factors(f) for f in exceptional))))
    assert exceptional_factors == (2, 3, 7, 11, 13, 19, 25, 31)
    fibers = []
    for factor in exceptional_factors:
        field = Extension(Poly(Prime(2)), to_coefficients(factor))
        ring = Poly(field)
        size = field.size
        histogram = chart_census(ring, (field.a,), brackets, tests, ordered=True)
        powers = [field.one]
        for _ in range(max(i for f in (*brackets, *tests[0], *tests[1]) for i, _ in f)):
            powers.append(field.mul(powers[-1], field.a))
        if all(evaluate_first(ring, f, powers) for f in brackets):
            outside = tuple(sum(not evaluate_first(ring, f, powers) for f in row) for row in tests[:2])
        else:
            outside = None
        fibers.append((factor.bit_length() - 1, size, histogram, outside))
    return tuple(baseline), len(horizontal), profiles, tuple(fibers)


def marked_joint(q):
    baseline, horizontal, profiles, fibers = chart_divisor_data()
    m = q.bit_length() - 1
    generic = q
    marked = Counter()
    for d, size, histogram, outside in fibers:
        if m % d:
            continue
        generic -= d
        for key, times in histogram.items():
            marked[key[:2]] += d * times
        if outside is not None:
            marked[outside] += d * (q - size)
    if generic:
        marked[baseline] += generic * (q - horizontal)
        for key, times in profiles.items():
            marked[key] += generic * times
    return {key: count for key, count in marked.items() if count}


def sextet_joint(q):
    """Raw histogram indexed by (three-chord centers, good fixed labels)."""
    if q < 8 or q & (q - 1):
        raise ValueError("the field order must be a power of two at least eight")
    marked = marked_joint(q)
    group = q * (q * q - 1)
    histogram = {}
    marginal = Counter()
    for key, times in marked.items():
        centers, good = key
        assert 1 <= good <= 6
        raw, remainder = divmod(times * group, 24 * good)
        assert not remainder
        histogram[centers, good] = raw
        marginal[centers] += raw
    for centers, raw in six_distribution(q).items():
        remaining = raw - marginal[centers]
        assert remaining >= 0
        if remaining:
            histogram[centers, 0] = remaining
    assert sum(histogram.values()) == comb(q + 1, 6)
    return dict(sorted(histogram.items()))


def near_full_distribution(q, missing):
    """Raw distribution at threshold (|S|-1)/2 for an even complement."""
    if q <= 1 or q & (q - 1) or missing < 0 or missing % 2 or q <= missing:
        raise ValueError("require binary q and a nonnegative even complement smaller than q")
    if missing >= 8:
        from conic_binary_complement_distribution import complement_distribution
        return complement_distribution(q, missing)
    if missing == 0:
        return {q * q - 1: 1}
    if missing == 2:
        return {3 * (q - 1): comb(q + 1, 2)}
    if missing == 4:
        return {15: comb(q + 1, 4)}
    result = Counter()
    for (centers, good), count in sextet_joint(q).items():
        result[centers + 3 * good] += count
    return dict(sorted(result.items()))


def complement_moments(q, missing):
    """Raw support count, first incidence and ordered second incidence."""
    if q <= 1 or q & (q - 1) or missing < 0 or missing % 2 or q <= missing:
        raise ValueError("require binary q and a nonnegative even complement smaller than q")
    a = missing // 2
    supports = comb(q + 1, missing)
    first = (missing + 1) * (q * q - 1) * comb(q // 2, a)
    if missing == 0:
        return supports, first, first * (first - 1)
    ordered = 0
    for signature, multiplicity in pair_graphs(q, 2).items():
        counts = joint_polynomial(signature, missing, (a, a), include_binary_fixed=True)
        ordered += multiplicity * counts.get((missing, a, a), 0)
    return supports, first, ordered


def translation_witnesses(field, finite):
    """Nonzero translations pairing all but one member of an odd affine set."""
    total = field.zero
    for label in finite:
        total = field.add(total, label)
    if len(finite) % 4 == 1:
        if total not in finite:
            return frozenset()
        remaining = finite - {total}
        if not remaining:
            raise ValueError("use the one-point affine formula for a two-label complement")
        first = next(iter(remaining))
        candidates = {field.add(first, label) for label in remaining if label != first}
        return frozenset(d for d in candidates if all(field.add(label, d) in remaining for label in remaining))
    candidates = {field.add(total, label) for label in finite} - {field.zero}
    return frozenset(d for d in candidates if
                     sum(field.add(label, d) in finite for label in finite) == len(finite) - 1)


def covering_complement_centers(field, points):
    """Count centers pairing an even complement of at least four labels."""
    add, mul = field.add, field.mul

    def chord(a, b):
        x, y = a
        u, v = b
        return mul(x, u), add(mul(x, v), mul(y, u)), mul(y, v)

    def normalize(coordinates):
        leading = next(c for c in coordinates if c != field.zero)
        inverse = field.inv(leading)
        return tuple(mul(c, inverse) for c in coordinates)

    points = tuple(map(normalize, points))
    candidates = set()
    first = points[0]
    for mate in points[1:]:
        one = chord(first, mate)
        rest = [label for label in points[1:] if label != mate]
        for partner in rest[1:]:
            two = chord(rest[0], partner)
            center = tuple(add(mul(one[(i + 1) % 3], two[(i + 2) % 3]),
                               mul(one[(i + 2) % 3], two[(i + 1) % 3])) for i in range(3))
            candidates.add(normalize(center))
    tested = set(points)
    count = 0
    for x, y, z in candidates:
        partners = (normalize((add(mul(u, y), mul(v, z)), add(mul(u, x), mul(v, y))))
                    for u, v in points)
        count += all(a != b and b in tested for a, b in zip(points, partners))
    return count


def maximal_chord_centers(q, complement):
    """Count maximal centers from one explicit even complement on a binary conic."""
    size = len(complement)
    if q <= 1 or q & (q - 1) or size % 2 or size >= q:
        raise ValueError("require binary q and an even complement smaller than q")
    if len(set(complement)) != size or any(not 0 <= t <= q for t in complement):
        raise ValueError("labels must be distinct, with q encoding infinity")
    if size in (0, 2):
        return next(iter(near_full_distribution(q, size)))
    field, _ = finite_field(q)
    m = q.bit_length() - 1

    def decode(t):
        if t == q:
            return field.one, field.zero
        value = field.evaluate_a(tuple((t >> i) & 1 for i in range(m)))
        return value, field.one

    points = tuple(decode(t) for t in complement)
    count = covering_complement_centers(field, points)
    for u, v in points:
        if v == field.zero:
            affine = {x for x, y in points if y != field.zero}
        else:
            affine = {field.inv(field.add(x, u)) if y != field.zero else field.zero
                      for x, y in points if (x, y) != (u, v)}
        count += len(translation_witnesses(field, affine))
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=int)
    parser.add_argument("--missing", type=int, default=6)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--labels", type=int, nargs="+")
    group.add_argument("--moments", action="store_true")
    args = parser.parse_args()
    if args.field is not None:
        if args.labels is not None:
            result = maximal_chord_centers(args.field, args.labels)
            print(json.dumps({"ok": True, "field": args.field, "complement": args.labels,
                              "maximum_threshold_centers": result}))
            return
        if args.moments:
            support_count, first, ordered = complement_moments(args.field, args.missing)
            print(json.dumps({"ok": True, "field": args.field, "missing": args.missing,
                              "supports": support_count, "first": first, "ordered_second": ordered}))
            return
        result = near_full_distribution(args.field, args.missing)
        print(json.dumps({"ok": True, "field": args.field, "missing": args.missing,
                          "raw_counts": result}))
        return
    if args.labels is not None or args.moments:
        parser.error("--labels and --moments require --field")
    from conic_general_center_moments import moment_totals
    checks = 0
    for q in (8, 16, 32, 64, 128, 256):
        field, values = finite_field(q)
        brackets, tests = sextet_chart()
        observed = chart_census(Poly(field), values, brackets, tests, ordered=True)
        assert marked_joint(q) == {key[:2]: times for key, times in observed.items()}
    for q in (8, 16, 32):
        distribution = near_full_distribution(q, 6)
        n = q + 1 - 6
        _, first, _, ordered = moment_totals(q, [n], (n - 1) // 2)[n]
        assert sum(k * v for k, v in distribution.items()) == first
        assert sum(k * (k - 1) * v for k, v in distribution.items()) == ordered
        checks += 1
    for q in (8, 16, 32, 64):
        for missing in range(0, min(9, q), 2):
            histogram = near_full_distribution(q, missing)
            assert complement_moments(q, missing) == (
                sum(histogram.values()),
                sum(k * v for k, v in histogram.items()),
                sum(k * (k - 1) * v for k, v in histogram.items()),
            )
    print(json.dumps({"ok": True, "checks": checks, "q16_missing6": near_full_distribution(16, 6)}))


if __name__ == "__main__":
    main()

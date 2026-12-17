"""Full center-count distribution for binary conic supports of even size."""

import argparse
from collections import Counter
import json
from math import comb, prod

from conic_general_center_moments import divisors_and_totients


def group_size(q):
    return q * (q * q - 1)


def gaussian(dimension, subdimension, base=2):
    return (prod(base**dimension - base**k for k in range(subdimension))
            // prod(base**subdimension - base**k for k in range(subdimension)))


def stable_under_subfield(q, n, u, tame):
    """Supports stabilized by one fixed copy of PGL(2,u)."""
    group = group_size(u)
    orbits, remainder = divmod(q - u - tame, group)
    assert not remainder
    total = 0
    selected_tame_sizes = (0, tame) if tame else (0,)
    for selected in selected_tame_sizes:
        complete, remainder = divmod(n - selected, group)
        if not remainder and complete >= 0:
            total += comb(orbits, complete)
    return total


def exact_subfield_counts(q, n, m, candidates):
    counts = {}
    for h in candidates:
        if m % h:
            continue
        u = 2**h
        group = group_size(u)
        tame = u * (u - 1) if m % (2 * h) == 0 else 0
        all_incidents = group_size(q) // group * stable_under_subfield(q, n, u, tame)
        larger = sum(group_size(2**k) // group * count for k, count in counts.items() if k % h == 0)
        assert all_incidents >= larger
        counts[h] = all_incidents - larger
    return counts


def exact_affine_counts(q, n, m, candidates, subfields):
    counts = {}
    for h in candidates:
        u = 2**h
        all_incidents = (q + 1) * gaussian(m, h) * comb(q // u, n // u)
        from_subfields = sum((2**k + 1) * gaussian(k, h) * count
                             for k, count in subfields.items() if k >= h)
        from_larger = sum(gaussian(k, h) * count for k, count in counts.items())
        assert all_incidents >= from_subfields + from_larger
        counts[h] = all_incidents - from_subfields - from_larger
    return counts


def dihedral_support_counts(q, r, subfields):
    """Invert the marked pair counts after removing subfield stabilizers."""
    weighted = {}
    orders = {d for bound in (r, r - 1) for d, _ in divisors_and_totients(bound)
              if d > 1 and ((q - 1) % d == 0 or (q + 1) % d == 0)}
    for d in sorted(orders, reverse=True):
        split = (q - 1) % d == 0
        cycles, remainder = divmod(q + 1 - 2 * split - d, 2 * d)
        assert cycles >= 0 and not remainder
        placements = comb(cycles, r // d) if r % d == 0 else 0
        if split and (r - 1) % d == 0:
            placements += comb(cycles, (r - 1) // d)
        weight = group_size(q) // 2 * placements
        for h, count in subfields.items():
            u = 2**h
            if (u - 1) % d == 0 or (u + 1) % d == 0:
                weight -= group_size(u) // 2 * count
        weighted[d] = weight - sum(n for k, n in weighted.items() if k % d == 0)
        assert weighted[d] >= 0 and weighted[d] % d == 0
    return {d: count // d for d, count in weighted.items() if count}


def binary_distribution(q, threshold):
    """Raw histogram for 2r points on the conic over F_q."""
    r = threshold
    if q <= 1 or q & (q - 1):
        raise ValueError("the field order must be a power of two")
    n = 2 * r
    if r < 1 or n > q + 1:
        raise ValueError("require a positive threshold with 2r <= q+1")
    total = comb(q + 1, n)
    if r == 1:
        return {q - 1: total}
    m = q.bit_length() - 1
    candidates = [h for h in range(m, 1, -1) if n % (2**h) == 0]
    subfields = exact_subfield_counts(q, n, m, candidates)
    affine = exact_affine_counts(q, n, m, candidates, subfields)
    heavy = Counter(dihedral_support_counts(q, r, subfields))
    for h, count in affine.items():
        heavy[2**h - 1] += count
    for h, count in subfields.items():
        heavy[4**h - 1] += count
    first = (q * q - 1) * comb(q // 2, r)
    heavy[1] = first - sum(k * n for k, n in heavy.items())
    heavy[0] = total - sum(heavy.values())
    assert min(heavy.values()) >= 0
    return {k: n for k, n in sorted(heavy.items()) if n}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=int)
    parser.add_argument("--threshold", type=int, default=4)
    args = parser.parse_args()
    if args.field is not None:
        rows = binary_distribution(args.field, args.threshold)
        print(json.dumps({"ok": True, "field": args.field, "r": args.threshold, "histogram": rows}))
        return
    from conic_general_center_moments import moment_totals

    checks = 0
    for q in (2, 4, 8, 16, 32, 64):
        for r in range(1, min(7, (q + 1) // 2) + 1):
            n = 2 * r
            rows = binary_distribution(q, r)
            count, red, blue, ordered = moment_totals(q, [n], r)[n]
            assert sum(rows.values()) == count
            assert sum(k * v for k, v in rows.items()) == red == blue
            assert sum(k * (k - 1) * v for k, v in rows.items()) == ordered
            checks += 1
    assert binary_distribution(8, 4) == {7: 9}
    assert binary_distribution(16, 4)[3] == 1360
    assert binary_distribution(16, 4)[7] == 510
    assert binary_distribution(16, 5)[5] == 408
    assert binary_distribution(16, 6) == {0: 4080, 3: 2040, 15: 68}
    assert binary_distribution(16, 8) == {15: 17}
    print(json.dumps({"ok": True, "moment_checks": checks, "q16_r4": binary_distribution(16, 4),
                      "q16_r5": binary_distribution(16, 5)}))


if __name__ == "__main__":
    main()

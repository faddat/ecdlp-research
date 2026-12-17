"""Exact projective stabilizer census for every subset size in characteristic two."""

import argparse
import json
from math import comb, gcd

from conic_binary_even_supports import gaussian, group_size
from conic_general_center_moments import divisors_and_totients


def choose_orbits(n, orbit_count, orbit_size, optional_sizes=()):
    """Fixed subsets from equal-size orbits and a bounded list of other orbits."""
    shifts = [0]
    for size in optional_sizes:
        shifts += [old + size for old in shifts]
    total = 0
    for shift in shifts:
        count, remainder = divmod(n - shift, orbit_size)
        if not remainder and count >= 0:
            total += comb(orbit_count, count)
    return total


def subfield_histogram(q, n, m):
    groups = {}
    for h in range(m, 1, -1):
        if m % h:
            continue
        u = 2**h
        gu = group_size(u)
        tame = u * (u - 1) if m % (2 * h) == 0 else 0
        optional = (u + 1, tame) if tame else (u + 1,)
        fixed = choose_orbits(n, (q - u - tame) // gu, gu, optional)
        all_incidents = group_size(q) // gu * fixed
        already_counted = sum(group_size(v) // gu * count
                              for v, count in groups.items() if (v.bit_length() - 1) % h == 0)
        exact = all_incidents - already_counted
        assert exact >= 0
        if exact:
            groups[u] = exact
    return groups


def dihedral_histogram(q, n, subfields, orders):
    groups = {}
    for c, torus in sorted(orders, reverse=True):
        split = torus == q - 1
        optional = (c, 2) if split else (c,)
        fixed = choose_orbits(n, (torus - c) // (2 * c), 2 * c, optional)
        all_incidents = group_size(q) // (2 * c) * fixed
        in_subfields = sum(group_size(u) // (2 * c) * count for u, count in subfields.items()
                           if (u - 1) % c == 0 or (u + 1) % c == 0)
        in_larger = sum(t // c * count for t, count in groups.items() if t % c == 0)
        exact = all_incidents - in_subfields - in_larger
        assert exact >= 0
        if exact:
            groups[c] = exact
    return groups


def affine_histogram(q, n, m, subfields, dihedral):
    groups = {}
    for e in range(m, 0, -1):
        u = 2**e
        if (n - n % 2) % u:
            continue
        common_torus = 2**gcd(e, m) - 1
        for g, _ in reversed(divisors_and_totients(common_torus)):
            k = next(d for d in range(1, gcd(e, m) + 1) if (2**d - 1) % g == 0)
            if g == 1:
                fixed = choose_orbits(n, q // u, u, (1,))
                copies = (q + 1) * gaussian(m, e)
            else:
                fixed = choose_orbits(n, (q // u - 1) // g, u * g, (1, u))
                copies = (q + 1) * gaussian(m // k, e // k, 2**k) * (q // u)

            def inside(v, multiplier):
                if v < u or multiplier % g:
                    return 0
                h = v.bit_length() - 1
                choices = gaussian(h // k, e // k, 2**k)
                return choices * (v // u) if g > 1 else choices

            in_subfields = sum((v + 1) * inside(v, v - 1) * count
                               for v, count in subfields.items())
            in_larger = sum(inside(v, multiplier) * count
                            for (v, multiplier), count in groups.items())
            in_dihedral = sum(t * count for t, count in dihedral.items()) if u == 2 else 0
            exact = copies * fixed - in_subfields - in_larger - in_dihedral
            assert exact >= 0
            if exact:
                groups[u, g] = exact
    return groups


def cyclic_histogram(q, n, subfields, dihedral, affine, orders):
    groups = {}
    for c, torus in sorted(orders, reverse=True):
        optional = (1, 1) if torus == q - 1 else ()
        fixed = choose_orbits(n, torus // c, c, optional)
        all_incidents = group_size(q) // (2 * torus) * fixed
        in_subfields = 0
        for u, count in subfields.items():
            for smaller_torus in (u - 1, u + 1):
                if smaller_torus % c == 0:
                    in_subfields += group_size(u) // (2 * smaller_torus) * count
        in_dihedral = sum(count for t, count in dihedral.items() if t % c == 0)
        in_affine = sum(u * count for (u, multiplier), count in affine.items() if multiplier % c == 0)
        in_larger = sum(count for t, count in groups.items() if t % c == 0)
        exact = all_incidents - in_subfields - in_dihedral - in_affine - in_larger
        assert exact >= 0
        if exact:
            groups[c] = exact
    return groups


def stabilizer_distribution(q, n):
    """Raw histogram keyed by (family, size parameter, multiplier order)."""
    if q <= 1 or q & (q - 1):
        raise ValueError("the field order must be a power of two")
    if not 0 <= n <= q + 1:
        raise ValueError("support size must be between zero and q+1")
    m = q.bit_length() - 1
    orders = [(d, torus) for torus in (q - 1, q + 1)
              for d, _ in divisors_and_totients(torus) if d > 1]
    subfield = subfield_histogram(q, n, m)
    dihedral = dihedral_histogram(q, n, subfield, orders)
    affine = affine_histogram(q, n, m, subfield, dihedral)
    cyclic = cyclic_histogram(q, n, subfield, dihedral, affine, orders)
    result = {
        **{("subfield", u, 1): count for u, count in subfield.items()},
        **{("dihedral", c, 1): count for c, count in dihedral.items()},
        **{("affine", u, g): count for (u, g), count in affine.items()},
        **{("cyclic", c, 1): count for c, count in cyclic.items()},
    }
    trivial = comb(q + 1, n) - sum(result.values())
    assert trivial >= 0
    if trivial:
        result["cyclic", 1, 1] = trivial
    return dict(sorted(result.items()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=int)
    parser.add_argument("--size", type=int)
    args = parser.parse_args()
    if args.field is not None and args.size is not None:
        rows = stabilizer_distribution(args.field, args.size)
        print(json.dumps({"ok": True, "field": args.field, "support_size": args.size,
                          "stabilizers": [[*kind, count] for kind, count in rows.items()]}))
        return
    if args.field is not None or args.size is not None:
        parser.error("--field and --size must be supplied together")
    from conic_binary_stabilizer_check import exhaustive
    checked = 0
    for m in (1, 2, 3, 4):
        q = 2**m
        expected = exhaustive(m)
        for n in range(q + 2):
            assert stabilizer_distribution(q, n) == expected[n]
            checked += comb(q + 1, n)
    print(json.dumps({"ok": True, "checked_subsets": checked}))


if __name__ == "__main__":
    main()

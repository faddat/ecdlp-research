"""Count seven-element supports avoiding six K4 intersection abscissae."""

import json
from itertools import chain, combinations, permutations, product
from math import comb


PRIMES = (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
WITNESS = (0, 1, 13, 23, 25, 27, 28)


def normalize(labels, first, second, prime, inverses):
    """Translate first to 0 and scale second to 1."""
    scale = inverses[(second - first) % prime]
    return tuple(sorted((x - first) * scale % prime for x in labels))


def normalized_realizable(prime, inverses):
    """All realizable six-sets containing 0 and 1, with no assigned edge labels."""
    ordinary = range(2, prime)
    representatives = set()
    # Edge order 01, 02, 03, 12, 13, 23. Place adjacent edges at a=0, b=1.
    # The incidence relation is A(f-b)=B(f-c). If A=B, it has no solution
    # because A is nonzero and b differs from c.
    for c, d, e in permutations(ordinary, 3):
        left = d * (e - c)
        right = e * (d - 1)
        denominator = (left - right) % prime
        if denominator:
            f = (left - right * c) * inverses[denominator] % prime
            labels = (0, 1, c, d, e, f)
            if len(set(labels)) == 6:
                representatives.add(tuple(sorted(labels)))

    # The 0 and 1 of a given six-set may label opposite edges. Allow every
    # ordered pair of labels as the inverse image of the distinguished 0,1.
    realizable = set()
    for labels in representatives:
        for first, second in permutations(labels, 2):
            realizable.add(normalize(labels, first, second, prime, inverses))
    return realizable


def avoids(support, realizable, prime, inverses):
    # First try omitting a point other than 0 or 1. These six-sets are
    # already normalized, which makes the most common lookups inexpensive.
    for index in (2, 3, 4, 5, 6, 0, 1):
        subset = support[:index] + support[index + 1:]
        if index < 2:
            subset = normalize(subset, subset[0], subset[1], prime, inverses)
        if subset in realizable:
            return False
    return True


def check_small_field(prime, realizable):
    """Enumerate four actual forms directly, independently of the cubic."""
    # Any realization containing the abscissa zero can relabel its two
    # intersecting forms first, then subtract one and scale the other to x.
    # For five more distinct abscissae the other forms have nonzero
    # intercepts and slopes different from 0 and 1.
    candidates = []
    for slope in range(2, prime):
        for intercept in range(1, prime):
            values = tuple((slope * x + intercept) % prime for x in range(prime))
            root0 = values.index(0)
            root1 = next(x for x, value in enumerate(values) if x == value)
            candidates.append((values, root0, root1))

    direct = set()
    for (g, a, b), (h, c, d) in combinations(candidates, 2):
        roots = {0, a, b, c, d}
        if len(roots) == 5:
            for x, (gx, hx) in enumerate(zip(g, h)):
                if gx == hx and x not in roots:
                    labels = roots | {x}
                    if 1 in labels:
                        direct.add(tuple(sorted(labels)))
                    break
    if realizable != direct:
        raise ArithmeticError(f"Direct geometry differs at p={prime}")


def check_witness(prime):
    """Check all admissible normalized pairs of other forms on the fixed support."""
    tested = 0
    largest = 0
    for a in WITNESS:
        # With the first two forms 0 and x-a, the other forms must each
        # contribute two distinct new support abscissae to realize six.
        candidates = []
        for slope in range(2, prime):
            for intercept in range(prime):
                values = tuple((slope * x + intercept) % prime for x in WITNESS)
                root0 = [x for x, value in zip(WITNESS, values) if value == 0]
                root1 = [x for x, value in zip(WITNESS, values) if value == (x - a) % prime]
                if len({a, *root0, *root1}) == 3:
                    candidates.append((values, root0[0], root1[0]))
        for (g, b, d), (h, c, e) in combinations(candidates, 2):
            roots = {a, b, c, d, e}
            roots.update(x for x, gx, hx in zip(WITNESS, g, h) if gx == hx)
            largest = max(largest, len(roots))
            tested += 1
    if (tested, largest) != (3045, 5):
        raise ArithmeticError("Direct witness verification failed")
    return {"normalized_pairs": tested, "maximum_distinct_abscissae": largest}


def check_extensions(prime, inverses, realizable):
    """Test every projective one-point extension of the unique seven-set class."""
    def forbidden_sixes(points):
        return sum(
            normalize(six, six[0], six[1], prime, inverses) in realizable
            for six in combinations(points, 6)
        )

    complement = [x for x in range(prime) if x not in WITNESS]
    counts = [forbidden_sixes(WITNESS + (x,)) for x in complement]
    # To test infinity in the same affine chart, map x to 1/(x-pole).
    # The chosen pole is outside WITNESS and infinity maps to zero.
    pole = complement[0]
    moved = tuple(inverses[(x - pole) % prime] for x in WITNESS) + (0,)
    infinity_count = forbidden_sixes(moved)
    counts.append(infinity_count)
    if len(counts) != prime + 1 - len(WITNESS) or min(counts) == 0:
        raise ArithmeticError("At least one projective extension was missed or passed")
    # Avoidance is inherited by subsets. A larger projective example would
    # give one of the tested extensions after matching its seven-set to WITNESS.
    return {"extensions_tested": len(counts), "min_forbidden_sixes": min(counts),
            "max_forbidden_sixes": max(counts), "infinity_forbidden_sixes": infinity_count,
            "projective_maximum_size": len(WITNESS)}


def check_projective_class(prime, inverses, realizable, avoiding_total):
    """Compare the finite PGL(2,p) images of WITNESS with the full census."""
    field = range(prime)
    # Normalize c=0 to d=1, and c!=0 to c=1. Exclude singular matrices.
    matrices = chain(
        ((a, b, 0, 1) for a in range(1, prime) for b in field),
        ((a, b, 1, d) for a, b, d in product(field, repeat=3) if (a * d - b) % prime),
    )
    images = set()
    matrix_count = finite_count = stabilizer = 0
    for a, b, c, d in matrices:
        matrix_count += 1
        denominators = [(c * x + d) % prime for x in WITNESS]
        if 0 in denominators:
            continue
        finite_count += 1
        image = tuple(sorted((a * x + b) * inverses[z] % prime
                             for x, z in zip(WITNESS, denominators)))
        images.add(image)
        stabilizer += image == WITNESS

    if matrix_count != prime * (prime**2 - 1) or len(images) != avoiding_total:
        raise ArithmeticError("The projective orbit does not account for the census")
    if stabilizer != 1 or finite_count != len(images):
        raise ArithmeticError("The witness should have a trivial projective stabilizer")
    # Under a fractional linear change each cubic monomial picks up the
    # same determinant cubed and the same six denominators. Check membership
    # numerically as well, including images that originally omit 0 or 1.
    for image in images:
        normalized = normalize(image, image[0], image[1], prime, inverses)
        if not avoids(normalized, realizable, prime, inverses):
            raise ArithmeticError("A finite projective image admits six intersections")
    return {"field": prime, "group_order": matrix_count, "stabilizer_order": stabilizer,
            "finite_images": len(images), "projective_classes": 1,
            "extensions": check_extensions(prime, inverses, realizable)}


def main():
    rows = []
    small_checks = []
    orbit = None
    for prime in PRIMES:
        inverses = [0] + [pow(x, -1, prime) for x in range(1, prime)]
        realizable = normalized_realizable(prime, inverses)
        if prime <= 13 or prime == 31:
            check_small_field(prime, realizable)
            small_checks.append(prime)
        if prime == 31 and not avoids(WITNESS, realizable, prime, inverses):
            raise ArithmeticError("The fixed F_31 witness should avoid the cubic")
        count = sum(
            avoids((0, 1) + rest, realizable, prime, inverses)
            for rest in combinations(range(2, prime), 5)
        )
        # Count incidences of an avoiding seven-set and an ordered pair in it.
        # Affine transitivity makes every ordered pair occur equally often.
        total, remainder = divmod(count * prime * (prime - 1), 7 * 6)
        if remainder:
            raise ArithmeticError("The ordered-pair count is inconsistent")
        if prime == 31:
            orbit = check_projective_class(prime, inverses, realizable, total)
        rows.append({
            "p": prime,
            "normalized_six_realizable": len(realizable),
            "normalized_seven_avoiding": count,
            "seven_avoiding": total,
            "seven_total": comb(prime, 7),
        })
    print(json.dumps({"ok": True, "rows": rows, "direct_field_checks": small_checks,
                      "direct_witness_check": check_witness(31), "projective_orbit": orbit}))


if __name__ == "__main__":
    main()

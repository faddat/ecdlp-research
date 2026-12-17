"""Profiles of seven conic parameters with a deletion of multiplicity >= 4."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
import json

from seven_centers_minimal import (
    I, ONE, ZERO, add, bracket, candidate_positions, chord, cross,
    exceptional_primes, mul, neg, prime_factors, split_evaluation,
)


class GaussianField:
    """Prime field or its extension by i, with an explicit split reduction."""

    def __init__(self, p, adjoin_i=False, root=None):
        self.p = p
        self.root = root
        self.degree = 2 if adjoin_i and root is None else 1
        self.evaluate = split_evaluation(p, root)

    def divide(self, a, b):
        assert b != ZERO
        numerator = mul(a, (b[0], -b[1]))
        denominator = b[0] ** 2 + b[1] ** 2
        if self.p:
            inverse = pow(denominator, -1, self.p)
            return self.evaluate(tuple(x * inverse for x in numerator))
        return tuple(Fraction(x) / denominator for x in numerator)

    def affine(self, homogeneous):
        u, v = map(self.evaluate, homogeneous)
        assert (u, v) != (ZERO, ZERO)
        return self.divide(v, u) if u != ZERO else None

    def product(self, a, b):
        return self.evaluate(mul(a, b))

    def elements(self):
        assert self.p
        for a in range(self.p):
            for b in range(self.p if self.degree == 2 else 1):
                yield a, b


def projective(point):
    return (ZERO, ONE) if point is None else (ONE, point)


def six_support(t):
    return tuple(map(projective, (None, ZERO, ONE, neg(ONE), t, neg(t))))


def pairings(labels):
    if not labels:
        yield ()
        return
    first, *rest = labels
    for index, partner in enumerate(rest):
        for remaining in pairings(rest[:index] + rest[index + 1:]):
            yield ((first, partner),) + remaining


MATCHINGS = tuple(pairings(list(range(6))))
assert len(MATCHINGS) == 15


def count_centers(six, field):
    def concurrent(matching):
        first, second, third = (chord(six[a], six[b]) for a, b in matching)
        intersection = cross(first, second)
        determinant = ZERO
        for a, b in zip(intersection, third):
            determinant = add(determinant, mul(a, b))
        return field.evaluate(determinant) == ZERO

    return sum(map(concurrent, MATCHINGS))


def direct_profile(support, field):
    points = tuple(map(projective, support))
    return tuple(count_centers(points[:i] + points[i + 1:], field) for i in range(7))


def point_key(point):
    return (0, ZERO) if point is None else (1, point)


def encode(point):
    return "infinity" if point is None else [str(value) for value in point]


def canonical_support(support, field):
    points = tuple(map(projective, support))
    brackets = [
        [field.evaluate(bracket(a, b)) for b in points]
        for a in points
    ]
    n = len(points)
    images = Counter()
    for a, b, c in permutations(range(n), 3):
        image = [point_key(None)]
        for x in range(n):
            if x != a:
                num = field.product(brackets[x][b], brackets[c][a])
                den = field.product(brackets[x][a], brackets[c][b])
                image.append(point_key(field.divide(num, den)))
        images[tuple(sorted(image))] += 1
    key = min(images)
    return key, images[key]


def extra_old_stabilizer_primes(six):
    """Primes that could turn a characteristic-zero non-automorphism into one."""
    brackets = [[bracket(a, b) for b in six] for a in six]
    exceptional = set()
    for a, b, c in permutations(range(6), 3):
        nonmember_prime_sets = []
        for x in range(6):
            image = (mul(brackets[x][a], brackets[c][b]), mul(brackets[x][b], brackets[c][a]))
            tests = [bracket(image, point) for point in six]
            if ZERO not in tests:
                nonmember_prime_sets.append({
                    p for u, v in tests for p in prime_factors(u * u + v * v)
                })
        if nonmember_prime_sets:
            exceptional.update(set.intersection(*nonmember_prime_sets))
    return sorted(exceptional)


def potential_collisions(six, example):
    directions = list(six)
    directions.extend(direction for _, direction in candidate_positions(six))
    obstructions = [bracket(projective(example), direction) for direction in directions]
    assert ZERO not in obstructions
    return sorted({p for u, v in obstructions for p in prime_factors(u * u + v * v)})


def generic_w(excluded, field):
    if not field.p:
        for n in range(len(excluded) + 1):
            if (n, 0) not in excluded:
                return field.degree, encode((n, 0))
        raise AssertionError("too many exclusions")

    for w in field.elements():
        if w not in excluded:
            return field.degree, encode(w)

    # A quadratic extension of the coefficient field always contains a new
    # direction. Give an explicit nonsquare over that coefficient field.
    squares = {field.product(w, w) for w in field.elements()}
    d = next(w for w in field.elements() if w not in squares)
    return 2 * field.degree, {"square_is": encode(d)}


def extension_rows(raw_six, target_budget, field):
    old = tuple(map(field.affine, raw_six))
    assert len(set(old)) == 6
    assert count_centers(tuple(map(projective, old)), field) == target_budget
    candidates = defaultdict(Counter)
    for deletion, direction in candidate_positions(raw_six):
        point = field.affine(direction)
        if point not in old:
            candidates[point][deletion] += 1

    groups = defaultdict(list)
    for w, counts in sorted(candidates.items(), key=lambda item: point_key(item[0])):
        ordered = tuple(counts[i] for i in range(6)) + (target_budget,)
        support = old + (w,)
        assert ordered == direct_profile(support, field)
        key, stabilizer = canonical_support(support, field)
        groups[tuple(sorted(ordered))].append((w, ordered, key, stabilizer))
    rows = []
    for profile, entries in sorted(groups.items()):
        by_orbit = defaultdict(list)
        for w, ordered, key, stabilizer in entries:
            by_orbit[key].append((w, ordered, stabilizer))
        orbits = []
        for entries_in_orbit in by_orbit.values():
            w, ordered, stabilizer = entries_in_orbit[0]
            assert all(item[2] == stabilizer for item in entries_in_orbit)
            orbits.append({
                "example_w": encode(w),
                "ordered_profile": ordered,
                "directions": len(entries_in_orbit),
                "stabilizer_order": stabilizer,
            })
        rows.append({
            "profile": profile,
            "minimum_degree": field.degree,
            "directions": len(entries),
            "orbits": orbits,
        })

    excluded = set(old) | set(candidates)
    degree, w = generic_w(excluded, field)
    _, old_stabilizer = canonical_support(old, field)
    return {
        "p": field.p,
        "root_i": field.root,
        "old_support": [encode(w) for w in old],
        "old_stabilizer_order": old_stabilizer,
        "excluded_directions": len(excluded),
        "marked_special_rows": rows,
        "generic_row": {
            "profile": (0,) * 6 + (target_budget,),
            "minimum_degree": degree,
            "example_w": w,
        },
    }


def branch(t, target_budget):
    six = six_support(t)
    exceptional = exceptional_primes(six)
    old_stabilizer_primes = extra_old_stabilizer_primes(six)
    assert set(old_stabilizer_primes) <= set(exceptional)
    adjoin_i = t == I
    char0 = extension_rows(six, target_budget, GaussianField(0, adjoin_i))
    specializations = []
    for p in exceptional:
        if p in (2, 5) or (p == 3 and not adjoin_i):
            continue
        roots = [r for r in range(p) if (r * r + 1) % p == 0] if adjoin_i else []
        for root in roots or [None]:
            specializations.append(extension_rows(six, target_budget, GaussianField(p, adjoin_i, root)))
    # This good reduction still has exactly enough rational directions for the
    # old sextet and all special extensions, so inspect its free row separately.
    p29 = extension_rows(six, target_budget, GaussianField(29, adjoin_i, 12 if adjoin_i else None))
    assert p29["generic_row"]["minimum_degree"] == 2
    assert p29["excluded_directions"] == char0["excluded_directions"] == 30
    result = {
        "exceptional_primes": exceptional,
        "extra_old_stabilizer_primes": old_stabilizer_primes,
        "potential_collision_primes_for_char0_free_example": potential_collisions(
            six, (2, 0) if adjoin_i else (4, 0)
        ),
        "characteristic_zero": char0,
        "exceptional_specializations": specializations,
        "good_reduction_over_F29": p29,
    }
    if not adjoin_i:
        result["good_reduction_over_F31"] = extension_rows(six, target_budget, GaussianField(31))
    return result


def certificate():
    p5 = GaussianField(5)
    subline = (None,) + tuple(p5.elements())
    raw_six = tuple(map(projective, subline))
    assert all(p5.affine(w) in subline for _, w in candidate_positions(raw_six))
    return {
        "T4": branch((3, 0), 4),
        "T6": branch(I, 6),
        "T10": extension_rows(raw_six, 10, p5),
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))

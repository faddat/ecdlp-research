"""Finish shared-edge elimination in exact number fields.

Tracked denominator primes suffice for specializing the calculations.
"""

from fractions import Fraction
from itertools import combinations, permutations, product
import json

from odd_involution_symbolic import (
    add, sub, mul, divide, neg, scale, prime_divisors,
)
from shared_edge_elimination import equations, generic_a, remove_forbidden_b, trim_b


class ResidueField:
    def __init__(self, polynomial):
        self.polynomial = polynomial
        self.exceptions = prime_divisors(polynomial[-1])

    def reduce(self, polynomial):
        return divide(polynomial, self.polynomial)[1]

    def mul(self, left, right):
        return self.reduce(mul(left, right))

    def inverse(self, value):
        a, b = self.polynomial, value
        c, d = (), (1,)
        while b:
            quotient, remainder = divide(a, b)
            a, b = b, remainder
            c, d = d, sub(c, mul(quotient, d))
        assert len(a) == 1, (self.polynomial, value, a)
        inverse = self.reduce(scale(c, 1 / Fraction(a[0])))
        assert self.mul(value, inverse) == (1,)
        for coefficient in inverse:
            self.exceptions |= prime_divisors(Fraction(coefficient).denominator)
        return inverse

    def gcd_b(self, left, right):
        while right:
            inv = self.inverse(right[-1])
            remainder = list(left)
            while remainder and len(remainder) >= len(right):
                position = len(remainder) - len(right)
                factor = self.mul(remainder[-1], inv)
                for j, coefficient in enumerate(right):
                    remainder[position + j] = sub(remainder[position + j], self.mul(factor, coefficient))
                while remainder and not remainder[-1]:
                    remainder.pop()
            left, right = right, tuple(remainder)
        if not left:
            return ()
        inverse = self.inverse(left[-1])
        return tuple(self.mul(coefficient, inverse) for coefficient in left)

    def value_b(self, polynomial, b):
        value = ()
        for coefficient in reversed(polynomial):
            value = add(self.mul(value, b), coefficient)
        return value

    def nonzero(self, value):
        if value:
            self.inverse(value)
        return bool(value)


def generic_points(include_extra=False):
    forms = equations()
    initial = generic_a()
    exceptions = set(initial["characteristics_requiring_separate_check"])
    points = []
    nonminimal = []
    branch_types = {}
    for candidate in initial["generic_a"]:
        a_min = candidate["polynomial"]
        if not a_min:
            raise AssertionError("This branch still has an unconstrained parameter")
        field = ResidueField(a_min)
        plain = {omitted: [tuple(field.reduce(coefficient) for coefficient in polynomial)
                           for _, polynomial in group] for omitted, group in forms.items()}
        normalized = {
            omitted: [trim_b(field.reduce(coefficient) for coefficient in remove_forbidden_b(polynomial))
                      for _, polynomial in group]
            for omitted, group in forms.items()
        }
        a = field.reduce((0, 1))
        a_inv = field.inverse(a)
        survivors = set()
        feasible_b = set()
        for i, j in candidate["pairs"]:
            common = field.gcd_b(normalized[0][i], normalized[1][j])
            branch_types[len(common)] = branch_types.get(len(common), 0) + 1
            branches = {common} if len(common) != 1 else set()
            for omitted in (4, 3, 5):
                restricted = set()
                for previous in branches:
                    for polynomial in normalized[omitted]:
                        divisor = field.gcd_b(previous, polynomial)
                        if len(divisor) != 1:
                            restricted.add(divisor)
                branches = restricted
            feasible_b.update(branches)
        for common in sorted(feasible_b):
            assert len(common) == 2, (a_min, common)
            b = neg(common[0])
            if b in survivors:
                continue
            survivors.add(b)
            labels = ((), a, b, (1,), field.mul(a, b), a_inv)
            if not all(field.nonzero(sub(x, y)) for x, y in combinations(labels, 2)):
                continue
            counts = [sum(not field.nonzero(field.value_b(poly, b)) for poly in group)
                      for group in plain.values()]
            if counts == [1] * 7:
                model, t, frame = match_model(field, a, b, a_inv)
                points.append({
                    "a_min": a_min, "b": [str(coefficient) for coefficient in b],
                    "model": model, "t": t, "frame": frame,
                })
            elif include_extra and all(counts):
                nonminimal.append({
                    "a_min": a_min, "b": [str(coefficient) for coefficient in b],
                    "counts": counts,
                })
        exceptions |= field.exceptions
    result = {"gcd_lengths": branch_types, "exceptions": sorted(exceptions), "points": points}
    if include_extra:
        result["positive_nonminimal"] = nonminimal
    return result


def match_model(field, a, b, a_inv):
    a_square = field.mul(a, a)
    roots = []
    for coefficients in product(range(-3, 4), repeat=3):
        x, y, z = coefficients
        t = add(add((x,), scale(a, y)), scale(a_square, z))
        t_square = field.mul(t, t)
        if not sub(sub(add(field.mul(t_square, t), t_square), scale(t, 2)), (1,)):
            roots.append((coefficients, t, t_square))
    assert len(roots) == 3, field.polynomial
    expected = {((1,), ()), ((), (1,)), ((1,), (1,))}
    expected.update((value, (1,)) for value in (a, b, field.mul(a, b), a_inv))

    def bracket(left, right):
        return sub(field.mul(left[0], right[1]), field.mul(left[1], right[0]))

    for coefficients, t, t_square in roots:
        beta = add((1,), scale(t, 2))
        alpha = sub(sub(scale(t_square, 2), scale(t, 2)), (1,))
        models = {
            "symmetric": ((1,), (-1,), alpha, neg(alpha), beta, neg(beta)),
            "asymmetric": ((), (1,), t_square, sub(add((1,), t), t_square), t, sub(t_square, (1,))),
        }
        for description, finite in models.items():
            points = (((1,), ()), *((value, (1,)) for value in finite))
            for frame in permutations(range(7), 3):
                infinity, zero, one = (points[index] for index in frame)
                left_scale, right_scale = bracket(one, infinity), bracket(one, zero)
                transported = [
                    (field.mul(bracket(p, zero), left_scale),
                     field.mul(bracket(p, infinity), right_scale))
                    for p in points
                ]
                if all(any(not bracket(p, q) for q in expected) for p in transported):
                    return description, coefficients, frame
    raise AssertionError((field.polynomial, a, b))


if __name__ == "__main__":
    import sys
    print(json.dumps(generic_points("--all-positive" in sys.argv), indent=2))

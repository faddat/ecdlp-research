"""Factor the binary chart divisors, including their geometric splitting."""

import json
from collections import Counter
from functools import cache
from itertools import product

from conic_profile_root_census import chart_equations
from t1000_centers import Field
from two_matching_generic import charts


def total_degree(coefficients):
    return max(a + b for a, b in coefficients)


def quotient(polynomial, factor, field):
    """Return the quotient by a monic polynomial, or None."""
    remaining = polynomial.copy()
    answer = {}
    x, y = max(factor)
    while remaining:
        u, v = max(remaining)
        if u < x or v < y:
            return None
        a, b = u - x, v - y
        scalar = remaining[u, v]
        answer[a, b] = scalar
        for (i, j), coefficient in factor.items():
            exponent = (i + a, j + b)
            value = remaining.get(exponent, 0) ^ field.mul[scalar][coefficient]
            if value:
                remaining[exponent] = value
            else:
                del remaining[exponent]
    return answer


@cache
def extension(degree):
    return Field(2**degree)


@cache
def monic_candidates(degree, extension_degree):
    """Every monic polynomial of exactly degree one or two."""
    assert 1 <= degree <= 2
    q = 2**extension_degree
    exponents = sorted((a, b) for a in range(degree + 1)
                       for b in range(degree + 1 - a))
    result = []
    for leading_index, leading in enumerate(exponents):
        for coefficients in product(range(q), repeat=leading_index):
            candidate = {e: c for e, c in zip(exponents, coefficients) if c}
            candidate[leading] = 1
            if total_degree(candidate) == degree:
                result.append(candidate)
    return tuple(result)


@cache
def factor_binary(terms):
    polynomial = {e: 1 for e in terms}
    degree = total_degree(polynomial)
    assert degree <= 5
    field = extension(1)
    for d in range(1, degree // 2 + 1):
        for candidate in monic_candidates(d, 1):
            if (other := quotient(polynomial, candidate, field)) is not None:
                return (tuple(sorted(candidate)), *factor_binary(tuple(sorted(other))))
    return (terms,)


@cache
def geometric_orbit(terms):
    """Return the Frobenius orbit length of the absolute components."""
    polynomial = {e: 1 for e in terms}
    degree = total_degree(polynomial)
    # Absolute components of an irreducible polynomial form a single orbit of
    # equal degrees. A candidate degree is at most floor(degree/2) for length>1.
    for length in range(2, degree + 1):
        if degree % length:
            continue
        field = extension(length)
        if any(quotient(polynomial, factor, field) is not None
               for factor in monic_candidates(degree // length, length)):
            return length
    return 1


def binary_terms(polynomial):
    return tuple(sorted(exponent for exponent, coefficient in polynomial.items()
                        if coefficient % 2))


def factors(terms):
    if terms and terms != ((0, 0),):
        return set(factor_binary(terms))
    return set()


def chart_divisors(brackets, tests):
    binary_brackets = [binary_terms(polynomial) for polynomial in brackets]
    if any(not terms for terms in binary_brackets):
        return None
    excluded = set().union(*(factors(terms) for terms in binary_brackets))
    baseline = [0] * 7
    divisors = {}
    for deletion, matches in enumerate(tests):
        for polynomial in matches:
            terms = binary_terms(polynomial)
            if not terms:
                baseline[deletion] += 1
            for factor in factors(terms) - excluded:
                divisors.setdefault(factor, [0] * 7)[deletion] += 1
    curves = [
        {"equation": factor, "orbit_length": geometric_orbit(factor),
         "profile": sorted(a + b for a, b in zip(baseline, changes))}
        for factor, changes in sorted(divisors.items())
    ]
    return {
        "baseline": sorted(baseline),
        "excluded": [{"equation": factor, "orbit_length": geometric_orbit(factor)}
                     for factor in sorted(excluded)],
        "curves": curves,
    }


def classify():
    return {
        name: chart_divisors(brackets, tests)
        for name, (brackets, tests) in zip(charts(), chart_equations())
    }


def main():
    result = classify()
    return {
        "ok": True,
        "charts": result,
        "component_orbits": {
            name: dict(sorted(Counter(curve["orbit_length"]
                                      for curve in row["excluded"] + row["curves"]).items()))
            for name, row in result.items() if row is not None
        },
    }


if __name__ == "__main__":
    print(json.dumps(main(), separators=(",", ":")))

"""Reproduce the exact-seven classification with a negative deletion."""

from collections import Counter
import json

from incomplete_direct_orbits import census as direct
from incomplete_orbit_counts import counts
from seven_centers_three_chart import run as triple_chart
from seven_centers_three_chart_binary import census as binary
from seven_centers_three_modular_orbits import classify_orbits
from seven_centers_three_orbits import run as triple_generic
from seven_centers_three_specialization import possible_bad_primes
from shared_edge_six_extensions import census as double_chart
from shared_edge_six_extensions_mod import census as double_modular


FIELD_ORDERS = (16, 17, 19, 23, 25, 27, 29, 31, 32, 37, 41, 43, 47, 49, 53, 59, 61, 64)
QUICK_FIELD_ORDERS = (16, 17, 19, 23, 25, 27, 29, 31, 32, 37, 43, 49)


def no_projective_root_mod(polynomial, prime):
    # Infinity tests the leading coefficient; all other points have denominator 1.
    return polynomial[-1] % prime != 0 and all(
        sum(coefficient * pow(a, i, prime) for i, coefficient in enumerate(polynomial)) % prime != 0
        for a in range(prime)
    )


def verify_rational_obstruction():
    triple = triple_chart()
    double = double_chart()
    assert not triple["generic_exact_seven"] and not double["generic_seven"]
    polynomials = [entry["z_polynomial"] for entry in triple["special_exact_seven"]]
    polynomials += [polynomial for polynomial, _ in double["exceptional_seven"]]
    polynomials.append((-1, -2, 1, 1))
    assert len(polynomials) == 21
    assert all(any(no_projective_root_mod(f, p) for p in (2, 3)) for f in polynomials)
    return len(polynomials)


def main(field_orders=QUICK_FIELD_ORDERS):
    generic = triple_generic()
    assert sorted((item["profile"], item["geometric_chart_count"], item["stabilizer_order"])
                  for item in generic) == [
        ((1, 1, 1, 1, 3), 18, 2),
        ((1, 1, 1, 1, 3), 36, 1),
        ((1, 1, 2, 3), 36, 1),
        ((1, 3, 3), 72, 1),
    ]
    assert binary()["ok"]
    double = double_modular()
    nontriple = {}
    for prime, degrees in double["seven_charts_by_minimal_t_degree"].items():
        for degree, profiles in degrees.items():
            for name, count in profiles.items():
                profile = tuple(value for value in map(int, name.split(",")) if value)
                if 3 not in profile:
                    nontriple[prime, degree, profile] = count
    assert nontriple == {
        (3, 3, (1, 2, 2, 2)): 48,
        (17, 1, (1, 1, 1, 2, 2)): 16,
        (19, 1, (1, 1, 1, 2, 2)): 16,
    }
    primes, cells, _ = possible_bad_primes()
    assert len(primes) == 35 and cells == 90
    for prime in primes:
        orbits = classify_orbits(prime)
        for degree in range(1, 13):
            eligible = Counter()
            for orbit in orbits:
                if degree % orbit["field_degree"] == 0:
                    eligible[orbit["profile"], orbit["stabilizer_order"]] += orbit["geometric_orbit_count"]
            expected = {key: value for key, value in counts(prime ** degree).items() if 3 in key[0]}
            assert eligible == expected, (prime, degree, eligible, expected)
    for q in field_orders:
        observed = {(profile, stabilizer): amount for profile, stabilizer, amount in direct(q)["orbits"]}
        assert observed == counts(q), (q, observed, counts(q))
    return {
        "ok": True,
        "double_exception_primes": len(double["candidate_primes"]),
        "triple_exception_primes": len(primes),
        "direct_fields": len(field_orders),
        "incomplete_binary_orbits_over_f16": counts(16)[((1, 1, 1, 1, 3), 2)],
        "rational_root_polynomials": verify_rational_obstruction(),
    }


if __name__ == "__main__":
    import sys
    fields = FIELD_ORDERS if "--full" in sys.argv else QUICK_FIELD_ORDERS
    print(json.dumps(main(fields), separators=(",", ":")))

"""Verify the additional-center orbit formulas from the independent certificates."""

from collections import Counter
import json

from all_positive_counts import orbit_counts, raw_counts
from all_positive_direct_census import census as direct
from shared_edge_char2_curves import census as binary_curves
from shared_edge_generic import generic_points
from shared_edge_modular_orbits import orbits as modular_orbits
from shared_edge_nonminimal_groups import run as generic_models


FIELD_ORDERS = (7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32, 37, 41, 43, 49, 64)


def main():
    generic = generic_points(include_extra=True)
    symbolic = generic_models(generic)
    assert len(symbolic) == 22
    assert binary_curves()["ok"]
    for prime in generic["exceptions"]:
        actual = modular_orbits(prime)
        if prime == 2:
            isolated = Counter()
            for entry in actual:
                key = (sum(entry["profile"]), len(entry["a_min"]) - 1, entry["stabilizer"])
                isolated[key] += entry["rational_orbits"]
            assert isolated == {(7, 4, 2): 4, (9, 4, 3): 2, (11, 4, 1): 1, (21, 3, 14): 1}
            continue
        for degree in range(1, 13):
            eligible = Counter()
            for entry in actual:
                if degree % (len(entry["a_min"]) - 1) == 0:
                    eligible[sum(entry["profile"]), entry["stabilizer"]] += entry["rational_orbits"]
            expected = orbit_counts(prime ** degree)
            expected.pop((7, 14), None)  # collinear exact-seven has no shared edge
            assert eligible == expected, (prime, degree, eligible, expected)
    for q in FIELD_ORDERS:
        assert direct(q) == raw_counts(q), q
    return {
        "ok": True,
        "symbolic_nonminimal_chart_pairs": len(symbolic),
        "exceptional_characteristics": len(generic["exceptions"]),
        "fields_directly_checked": len(FIELD_ORDERS),
        "raw_f16": raw_counts(16),
        "raw_f64": raw_counts(64),
    }


if __name__ == "__main__":
    print(json.dumps(main(), separators=(",", ":")))

"""Reproduce the full classification certificate with only the Python standard library."""

from collections import Counter
import json

from asymmetric_odd_exact import cert as odd_asymmetric
from binary_good_count_check import verify as binary_tangent
from edge_partition_census import census as partition_census
from edge_partition_exception import solve as exclude_partition
from shared_edge_generic import generic_points
from shared_edge_modular import run as modular_points
from t1022_binary_stabilizer import finite_stabilized_supports, symbolic_classification
from t1023_reproduce import run as run_certificate


ASYMMETRIC = "12 34 56;02 35 46;01 36 45;01 24 56;02 15 36;03 12 46;03 15 24"
SYMMETRIC = "12 34 56;02 35 46;01 36 45;01 24 56;05 13 26;02 14 36;04 12 35"
EXCEPTION_17 = "12 34 56;03 24 56;03 15 46;05 12 46;02 16 35;04 13 26;03 12 45"
BINARY = "12 34 56;03 24 56;03 15 46;05 12 46;02 16 35;02 14 36;02 13 45"


def expected_types(p):
    if p == 2:
        return {BINARY: 56}
    if p in (7, 13):
        return {}
    types = {ASYMMETRIC: 36, SYMMETRIC: 12}
    if p == 17:
        types[EXCEPTION_17] = 16
    return types


def verify_modular(p):
    data = modular_points(p)
    assert data["exact_chart_pairs_by_type"] == expected_types(p)
    assert len(data["nonunique_positive_curves"]) == (4 if p == 2 else 0)
    for candidate in data["positive_fibers"]:
        for fiber in candidate["fibers"]:
            if "type" not in fiber:
                continue
            assert len(fiber["b_gcd"]) == 2
            if fiber["type"] == BINARY:
                degree = 4
            elif fiber["type"] == EXCEPTION_17 or p % 7 in (1, 6):
                degree = 1
            else:
                degree = 3
            assert len(candidate["a"]) == degree + 1
    return sum(data["exact_chart_pairs_by_type"].values())


def main():
    partitions = partition_census()
    _, primes, excluded = exclude_partition()
    assert primes == [13] and excluded[13][1] == [4, 1, 1, 1, 1, 1, 1]
    generic = generic_points()
    assert Counter(entry["model"] for entry in generic["points"]) == {
        "asymmetric": 12, "symmetric": 4,
    }
    assert generic["exceptions"] == [
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 43, 73, 103, 109, 157, 163,
    ]
    modular_totals = {p: verify_modular(p) for p in generic["exceptions"]}
    symbolic_classification()
    binary_count, binary_representatives = finite_stabilized_supports()
    assert len(binary_representatives) == 4 and binary_count == 32
    tangent_counts = [
        binary_tangent(m, polynomial)["N0"]
        for m, polynomial in ((3, 0xB), (4, 0x13), (5, 0x25), (6, 0x43), (7, 0x83), (8, 0x11B))
    ]
    assert tangent_counts == [0, 0, 0, 819, 9144, 86700]
    asymmetric = odd_asymmetric()
    assert asymmetric["center_triangle_norms"] == {1: 33, 8: 2}
    assert set(asymmetric["exceptional"]) == {2, 7, 13}
    assert run_certificate("t1023_reproduce.py")["raw_f17"] == 2448
    return {
        "ok": True,
        "edge_partitions": partitions["labeledCount"],
        "edge_partition_classes": len(partitions["classes"]),
        "exceptional_primes": len(modular_totals),
        "modular_chart_counts": modular_totals,
        "binary_good_subspaces": tangent_counts,
    }


if __name__ == "__main__":
    print(json.dumps(main(), separators=(",", ":")))

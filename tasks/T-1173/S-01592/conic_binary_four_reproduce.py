"""Reproduce the binary field criterion and its projective orbit counts."""

import json

from binary_four_orbits import binary_orbits
from max_one_binary_four import census
from max_one_existence import examples


def main():
    certificate = census()
    assert certificate["generic_cells"] == 526
    assert len(certificate["a_factors"]) == 23
    assert certificate["a_resultant_pair_count"] == 6480
    assert certificate["solution_field_degrees"] == [5, 6]
    witness = examples()["binary_four_positive_models"]
    assert sorted(witness) == [5, 6]
    results = [binary_orbits(32), binary_orbits(64)]
    assert [row["projective_orbits_by_stabilizer"] for row in results] == [{1: 25}, {1: 6}]
    assert [row["frobenius_cycles"] for row in results] == [[[5, 1, 5]], [[6, 1, 1]]]
    raw = [row["raw"] for row in results]
    assert raw == [818400, 1572480]
    print(json.dumps({"ok": True, "degrees": [5, 6], "projective_orbits": [25, 6],
                      "frobenius_cycles": [5, 1], "raw_counts": raw}))


if __name__ == "__main__":
    main()

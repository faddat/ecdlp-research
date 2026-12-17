"""Verify the high-count exclusions and all seven sharp profiles."""

import json

from t1023_reproduce import run


if __name__ == "__main__":
    high = run("seven_centers_minimal.py")
    census = run("seven_centers_incomplete.py")
    expected = {
        "13": (1, 1, 1, 1, 1, 1, 1),
        "16": (1, 1, 1, 1, 3),
        "17": (1, 1, 1, 2, 2),
        "19": (2, 2, 3),
        "23": (1, 1, 2, 3),
        "27": (1, 2, 2, 2),
        "31": (1, 3, 3),
    }
    profiles = {
        field: tuple(sorted(count for count in sample["deletion_counts"] if count))
        for field, sample in census["examples"].items()
    }
    assert profiles == expected
    assert census["minimal_order"] == 16 and census["minimal_counterexamples_raw"] == 4080
    print(json.dumps({
        "ok": True, "minimum_positive_deletions": min(map(len, profiles.values())),
        "minimum_incomplete_field": census["minimal_order"],
        "number_of_profiles": len(profiles),
        "exceptional_primes": [high["base_four"]["exceptional_primes"],
                               high["base_six"]["exceptional_primes"]],
    }, separators=(",", ":")))

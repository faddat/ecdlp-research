"""Reproduce all sorted seven-deletion profiles and their minimum field orders."""

import argparse
from collections import Counter
from functools import cache
import json

from conic_deletion_profiles_direct import census as direct_census
from max_three_profile_cells import field_profile_counts as triple_field_counts
from max_three_profile_cells import modular_model, rational_model, specialization_certificate
from max_two_profile_cells import analyze as double_cells
from max_two_profile_cells import integer_data as double_integer_data
from max_two_profile_cells import raw_counts as double_raw_counts
from seven_centers_high_profiles import certificate as high_certificate
from t1000_centers import prime_power


@cache
def double_certificate():
    candidates, comparisons, atoms, primes = double_integer_data()
    rational = double_cells(candidates, comparisons, atoms, 0)
    exceptional = {
        str(p): double_cells(candidates, comparisons, atoms, p)
        for p in primes
        if p != 2
    }
    return {"char_zero": rational, "exceptional": exceptional}, len(primes)


def code(profile, width=7):
    return tuple(map(int, profile.zfill(width)))


def triple_types(model):
    if model.get("all_inadmissible"):
        return set()
    return {
        (0, 0, 0, 0, 0, 0, 3),
        *(code(key) for cell in (model["generic"], *model["special"])
          for key in cell["profile_counts"]),
    }


def high_rows(model):
    for kind in ("T4", "T6"):
        yield model[kind]["characteristic_zero"]
        yield from model[kind]["exceptional_specializations"]
    yield model["T10"]


def possible_profiles(two, high):
    low = {
        (0,) * (7 - size) + (1,) * size
        for size in (0, 1, 2, 3, 4, 5, 7)
    }
    small = {(0, 0, 0, 0, 0, 0, 2)}
    for cell in (two["char_zero"], *two["exceptional"].values()):
        small.update(map(code, cell["model_by_t_degree"]))
    primes, cells, bits = specialization_certificate()
    triple = triple_types(rational_model())
    for p in primes:
        triple.update(triple_types(modular_model(p)))
    big = set()
    for row in high_rows(high):
        big.add(tuple(row["generic_row"]["profile"]))
        big.update(tuple(record["profile"]) for record in row["marked_special_rows"])
    return (low, small, triple, big), (len(primes), cells, bits)


def high_raw_counts(data, p, degree):
    q = p ** degree
    if q < 7 or p == 2:
        return {}
    if p == 5:
        branches = [data["T10"]]
    else:
        branches = []
        if p != 3:
            branch = data["T4"]
            branches.append(next((row for row in branch["exceptional_specializations"]
                                  if row["p"] == p), branch["characteristic_zero"]))
        if q % 4 == 1:
            branch = data["T6"]
            branches.append(next((row for row in branch["exceptional_specializations"]
                                  if row["p"] == p), branch["characteristic_zero"]))
    group_size = q * (q * q - 1)
    counts = {}
    for branch in branches:
        generic_profile = tuple(branch["generic_row"]["profile"])
        maximum = max(generic_profile)
        free = q + 1 - branch["excluded_directions"]
        assert free >= 0
        types = {tuple(row["profile"]): row["directions"]
                 for row in branch["marked_special_rows"]}
        types[generic_profile] = free
        for profile, marked in types.items():
            if not marked or max(profile) != maximum:
                continue
            quotient, remainder = divmod(
                marked * group_size, branch["old_stabilizer_order"] * profile.count(maximum)
            )
            assert remainder == 0 and profile not in counts
            counts[profile] = quotient
    return counts


def predicted_above_one(two, high, p, degree):
    double = {code(key): value for key, value in double_raw_counts(two, p, degree).items()}
    triple = {
        code(key): row["seven_sets"]
        for key, row in triple_field_counts(p, degree)["profiles"].items()
    }
    return double | triple | high_raw_counts(high, p, degree)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Repeat the census through order 61")
    parser.add_argument("--field", nargs=2, type=int, metavar=("P", "D"))
    args = parser.parse_args(argv)
    two, two_primes = double_certificate()
    high = high_certificate()
    if args.field:
        p, degree = args.field
        if p < 2 or prime_power(p) != (p, 1) or degree < 1:
            parser.error("--field needs a prime and a positive degree")
        prediction = predicted_above_one(two, high, p, degree)
        return {"field": p ** degree, "profiles_above_one": sorted(prediction.items())}

    branches, (three_primes, three_cells, bits) = possible_profiles(two, high)
    assert tuple(map(len, branches)) == (7, 14, 16, 15)
    assert (two_primes, three_primes, three_cells, bits) == (58, 35, 90, 11)
    possible = set.union(*branches)
    minima = {}
    limit = 61 if args.full else 37
    orders = [q for q in range(7, limit + 1) if prime_power(q)]
    for q in orders:
        direct = direct_census(q)
        p, degree = prime_power(q)
        computed = {
            tuple(row["profile"]): row["count"]
            for row in direct["profiles"]
            if max(row["profile"]) > 1
        }
        assert computed == predicted_above_one(two, high, p, degree), q
        for row in direct["profiles"]:
            profile = tuple(row["profile"])
            minima.setdefault(profile, {
                "field": q, "modulus": direct["modulus"],
                "representative": row["representative"], "deletions": row["deletions"],
            })
    assert set(minima) == possible
    assert max(row["field"] for row in minima.values()) == 37
    by_total = Counter(map(sum, possible))
    return {
        "ok": True, "profiles": len(possible), "branch_sizes": list(map(len, branches)),
        "largest_first_field": 37, "census_fields": orders,
        "profiles_per_total": dict(sorted(by_total.items())),
        "minimum_models": [{"profile": key, **minima[key]} for key in sorted(minima)],
    }


if __name__ == "__main__":
    print(json.dumps(main(), separators=(",", ":")))

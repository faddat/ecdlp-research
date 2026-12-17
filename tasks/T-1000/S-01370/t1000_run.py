import json
from math import comb

from t1000_centers import Field, center_witnesses, frame_census, prime_power, raw_histogram
from t1000_heptagon import classify_heptagon, scaling_orbits
from t1000_independent import run_census
from t1000_orbits import classify


def run():
    independent_counts = {row["q"]: row for row in run_census()}
    expected_histograms = {
        7: {28: 8},
        8: {21: 36},
        9: {18: 120},
        11: {},
        13: {7: 156, 9: 1092, 10: 364, 12: 1820},
    }
    fields = []
    for q in range(6, 14):
        factorization = prime_power(q)
        if factorization is None:
            continue
        field = Field(q)
        witnesses = center_witnesses(field)
        histogram, hits = frame_census(field, witnesses)
        raw = raw_histogram(field, histogram)
        assert raw == expected_histograms[q], (q, raw)
        counts = independent_counts[q]
        assert counts["raw_seven"] == comb(q + 1, 7)
        assert counts["positive_center_histogram"] == raw
        assert counts["all_positive"] == sum(raw.values())
        assert counts["exactly_seven_centers"] == raw.get(7, 0)
        fields.append({"q": q, "raw_seven": counts["raw_seven"], "positive_histogram": raw})
        if hits:
            assert q == 13
            classes = classify(field, hits)
            assert len(classes) == 1
            assert classes[0]["raw_orbit_size"] == counts["exactly_seven_centers"] == 156
            assert len(classes[0]["stabilizer"]) == len(counts["stabilizer"]) == 14
            representative = classes[0]["representative"]
            full_mask = sum(1 << x for x in representative)
            centers = {x: witnesses[full_mask ^ (1 << x)] for x in representative}
            assert all(len(triples) == 1 for triples in centers.values())
            break
    else:
        raise AssertionError("Expected an extremal seven-set by q=13")

    assert set(independent_counts) == set(expected_histograms) == {row["q"] for row in fields}
    records, norms, reductions = classify_heptagon()
    assert dict(norms) == {0: 1, 7**3: 9, 7**5: 3, 2**6 * 7**3: 2}
    assert set(reductions) == {2}
    assert set(reductions[2]) == {"((1, 3), (2, 6), (4, 5))", "((1, 5), (2, 3), (4, 6))"}
    assert all(gcd == (1,) * 7 for gcd in reductions[2].values())
    return {
        "ok": True,
        "threshold": q,
        "raw_extremizers": raw[7],
        "extremal_orbits": len(classes),
        "stabilizer_order": len(classes[0]["stabilizer"]),
        "exceptional_characteristics": sorted(reductions),
        "fields": fields,
        "orbit": classes[0],
        "centers_by_deleted_point": centers,
        "norm_histogram": norms,
        "heptagon_matching_orbits": scaling_orbits(records),
    }


if __name__ == '__main__':
    print(json.dumps(run()))

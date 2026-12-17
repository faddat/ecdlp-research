"""Compare the symbolic center distribution with a direct projective-plane census."""

import json

from binary_census import census
from binary_factors import distribution, specialized, verify_symbolic


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the symbolic certificate")
    verify_symbolic()
    factors = specialized()
    if sum(map(len, factors.values())) != 28:
        raise ArithmeticError("Incomplete specialized determinant table")
    records = []
    for m in range(3, 7):
        prediction = distribution(m)
        q = prediction["q"]
        rows, _, _, witness = census(q)
        measured = {n: raw for n, raw, _, _ in rows}
        expected = {7 + 2*d: prediction[f"N{d}"] for d in (0, 1, 2, 7)
                    if prediction[f"N{d}"] != 0}
        if measured != expected:
            raise ArithmeticError(f"The symbolic and direct counts disagree for q={q}")
        projective = {n: orbits for n, _, _, orbits in rows}
        if projective.get(7, 0) != prediction["N0_projective_orbits"]:
            raise ArithmeticError("The direct orbit count disagrees with the stabilizer calculation")
        records.append({"field": q, "distribution": measured, "seven_center_orbits": projective.get(7, 0),
                        "witness": witness, "projective_images": prediction["N0_projective_images"]})
    first = next(r for r in records if r["witness"])
    print(json.dumps({"ok": True, "fields": len(records), "matching_determinants": 105,
                      "specialized_cubics": 28, "threshold": first["field"],
                      "tight_subspaces": first["distribution"][7],
                      "tight_orbits": first["seven_center_orbits"],
                      "raw_seven_sets": first["projective_images"], "censuses": records},
                     separators=(",", ":")))


if __name__ == "__main__":
    main()

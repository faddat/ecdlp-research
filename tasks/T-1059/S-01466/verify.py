"""Pure-Python stdlib verifier for T-1059 (Xedni dependence census, < 45 s).
Re-certifies all 5 prime-order curves (2^8..2^20), runs all 4 exact Fraction
positive controls (including MITM == naive cross-check and planted 3-pt/5-pt/torsion
relations), re-runs the entire 40-cell (600-trial) exact Fraction census from seed
202612171059, verifies exact agreement with census_results.json (including direct
Fraction check sum c_i P_i == O on any relation certificate), and asserts runtime < 45 s.
"""
from fractions import Fraction
import json, time
from pathlib import Path
from run_census import run_census, ec_lincomb_q


def main():
    t0 = time.time()
    here = Path(__file__).resolve().parent
    ref = json.loads((here / "census_results.json").read_text())
    live = run_census()

    assert live["seed"] == ref["seed"]
    assert live["controls"] == ref["controls"]
    assert len(live["cells"]) == len(ref["cells"]) == 40
    for c_live, c_ref in zip(live["cells"], ref["cells"]):
        for k in ("p", "bits", "r", "s", "m_finite", "trials", "B", "B_ideal",
                  "reduced_due_to_budget", "vectors_per_trial", "mean_height_bits",
                  "max_height_bits", "relations_found", "frequency", "resamples", "fraction_adds"):
            assert c_live[k] == c_ref[k], (c_live["p"], c_live["s"], k, c_live[k], c_ref[k])

    assert live["certificates"] == ref["certificates"]
    for cert in live["certificates"]:
        A = Fraction(cert["A"])
        B_c = Fraction(cert["B_curve"])
        pts = [(Fraction(x), Fraction(y)) for x, y in cert["finite_images"]]
        for x, y in pts:
            assert y * y == x * x * x + A * x + B_c
        for vec in cert["relations"]:
            assert any(vec) and ec_lincomb_q(vec, pts, A) is None

    elapsed = round(time.time() - t0, 2)
    assert elapsed < 45.0, f"Verifier exceeded 45s budget: {elapsed}s"
    tot = live["totals"]
    out = {
        "ok": True,
        "size_classes": tot["size_classes"],
        "cells": tot["cells"],
        "reduced_cells": tot["reduced_cells"],
        "trials": tot["trials"],
        "vectors_checked": tot["vectors_checked"],
        "fraction_adds": tot["fraction_adds"],
        "relations_found": tot["relations_found"],
        "resamples": tot["resamples"],
        "controls_ok": True,
        "seconds": elapsed,
        "under_45s": elapsed < 45.0,
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()

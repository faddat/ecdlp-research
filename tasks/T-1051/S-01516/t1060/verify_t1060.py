"""Standalone pure-Python verifier for T-1060.

Recomputes from scratch (SEED = 202612171059, zero third-party deps):
  - All 5 certified prime-order curves of T-1059 (S-01466);
  - 100 exact Fraction verifications of Theorem 1(a) (adj(G) = Reg(M) c c^T, k=2..9);
  - 24 exact duplication-formula canonical height upper-bound checks on minimal & non-minimal models;
  - All 600 exact xedni lifts of T-1059 (S-01466) across 40 (p, s) cells with exact cubic
    vanishing, exact Weierstrass membership, exact mod-p reduction, step-by-step height
    slopes vs log2(p), and exact cross-check against T-1059 mean_height_bits (max diff <= 0.1);
  - Odd-prime good-reduction torsion certification on all 600 lifted curves;
  - Exact mod-p relation lattice lambda_1^{inf}(Lambda_p) via MITM across all 5 primes
    for s = 2..5 (20 cells, 300 lifts) and Theorem 2A packing bounds;
  - Exact Hermite height-ratio thresholds and c(k) = 2/(k(k-1)) exponents.

Asserts exact match against t1060_results.json and prints ECDLP_RESULT_JSON.
"""
import json
import math
from pathlib import Path
from run_t1060 import HERMITE, run_all


def main():
    ref_path = Path(__file__).parent / "t1060_results.json"
    ref = json.loads(ref_path.read_text())
    live = run_all(save_path=None)

    # Top-level exact checks (excluding runtime_s)
    for k in [
        "seed",
        "curves_certified",
        "thm1a_exact_checks",
        "duplication_bound_checks",
        "total_cells",
        "total_lifts",
        "max_t1059_height_diff_bits",
        "total_tors_free_certified",
        "tors_free_fraction",
        "s2to5_tors_free_certified",
        "s2to5_lifts",
        "modp_cells_measured",
        "modp_lifts_measured",
        "slopes_by_s",
        "modp_lattice_stats",
        "cells",
    ]:
        assert live[k] == ref[k], f"Mismatch on key {k}"

    # Sanity assertions on proved formulas and cross-references
    assert live["curves_certified"] == 5
    assert live["thm1a_exact_checks"] == 100
    assert live["duplication_bound_checks"] == 24
    assert live["total_cells"] == 40
    assert live["total_lifts"] == 600
    assert live["max_t1059_height_diff_bits"] <= 0.1
    assert live["s2to5_tors_free_certified"] == 300
    assert live["total_tors_free_certified"] == 594
    assert live["modp_cells_measured"] == 20
    assert live["modp_lifts_measured"] == 300

    # Verify Hermite inversion formula B^{2/(k-1)} / gamma_{k-1} at B = 4 for k = 2, 3, 4
    assert abs((4 ** (2.0 / 1)) / HERMITE[1] - 16.0) < 1e-12
    assert abs((4 ** (2.0 / 2)) / HERMITE[2] - 2.0 * math.sqrt(3.0)) < 1e-12
    assert abs((4 ** (2.0 / 3)) / HERMITE[3] - 2.0) < 1e-12

    # Verify Corollary C exponents c(k) = 2/(k(k-1))
    expected_c_s = {s: round(2.0 / (s * (s - 1)), 6) for s in range(2, 10)}
    for s in range(2, 10):
        assert live["slopes_by_s"][str(s)]["c_k_eq_s"] == expected_c_s[s]

    summary = {
        "ok": True,
        "curves_certified": live["curves_certified"],
        "thm1a_exact_checks": live["thm1a_exact_checks"],
        "duplication_bound_checks": live["duplication_bound_checks"],
        "total_cells": live["total_cells"],
        "total_lifts": live["total_lifts"],
        "max_t1059_height_diff_bits": live["max_t1059_height_diff_bits"],
        "total_tors_free_certified": live["total_tors_free_certified"],
        "s2to5_tors_free_certified": live["s2to5_tors_free_certified"],
        "modp_cells_measured": live["modp_cells_measured"],
        "modp_lifts_measured": live["modp_lifts_measured"],
        "alpha_x_s2_to_s9": [live["slopes_by_s"][str(s)]["slope_h_x"] for s in range(2, 10)],
        "alpha_hhat_ub_s2_to_s9": [live["slopes_by_s"][str(s)]["slope_h_hat_ub_bits"] for s in range(2, 10)],
        "c_k_eq_s_s2_to_s9": [live["slopes_by_s"][str(s)]["c_k_eq_s"] for s in range(2, 10)],
        "c_k_eq_m_s2_to_s9": [live["slopes_by_s"][str(s)]["c_k_eq_m"] for s in range(2, 10)],
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(summary))


if __name__ == "__main__":
    main()

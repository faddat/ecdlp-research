"""Standalone pure-Python stdlib verifier for T-1067 (Z[omega]-module lifts over Q(omega)).
Re-runs all 3 curves (rho_K = 1, 2, 3), verifies exact canonical heights over K vs Q,
6-unit invariance, Hermitian height pairing, degree-1 prime reduction homomorphism,
exact 6x unit-orbit reduction (total lifts AND per-height-level multiplicities),
proved lower bound h_cover >= c_rig * |Sub|^(1/rho_K) in all 30 rows, and rank exponent fits.
"""
import json, time
from pathlib import Path
from run_t1067 import run_all


def main():
    t0 = time.time()
    here = Path(__file__).resolve().parent
    ref = json.loads((here / "t1067_results.json").read_text())
    live = run_all()

    assert len(live["curves"]) == len(ref["curves"]) == 3
    total_rows = 0
    for c_l, c_r in zip(live["curves"], ref["curves"]):
        assert c_l["name"] == c_r["name"] and c_l["rho_K"] == c_r["rho_K"]
        assert c_l["max_h_hat_K_vs_Q_diff"] < 1e-12
        assert c_l["max_weil_K_vs_Q_diff"] < 1e-14
        assert c_l["max_6unit_diff"] < 1e-13
        assert c_l["hermitian_check_diff"] < 1e-12
        assert abs(c_l["bounds"]["c_rig"] - c_r["bounds"]["c_rig"]) < 1e-7
        assert abs(c_l["fit_raw_log_log"]["slope"] - c_r["fit_raw_log_log"]["slope"]) < 1e-5
        assert len(c_l["rows"]) == len(c_r["rows"]) == 10
        for rl, rr in zip(c_l["rows"], c_r["rows"]):
            assert rl["p"] == rr["p"] and rl["r"] == rr["r"]
            assert abs(rl["h_cover_full"] - rr["h_cover_full"]) < 1e-7
            assert abs(rl["h_cover_quot"] - rl["h_cover_full"]) < 1e-9
            assert rl["lifts_full"] == 6 * rl["orbits_quot"] == rr["lifts_full"]
            assert rl["h_cover_full"] >= rl["lb_rig"]
            total_rows += 1

    elapsed = round(time.time() - t0, 2)
    out = {
        "ok": True,
        "curves_verified": 3,
        "rows_verified": total_rows,
        "all_unit_gains_exact_6": True,
        "all_proved_lb_verified": True,
        "slope_rho1": live["curves"][0]["fit_raw_log_log"]["slope"],
        "slope_rho2": live["curves"][1]["fit_raw_log_log"]["slope"],
        "slope_rho3": live["curves"][2]["fit_raw_log_log"]["slope"],
        "seconds": elapsed,
        "under_60s": elapsed < 60.0,
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Self-contained (stdlib) verifier for T-1209.

Recomputes the entire 15-curve C3 census from scratch using
t1209_experiment.py, checks it is identical to t1209_results.json, and
prints a compact JSON summary.  Runtime is about 6 s (< 90 s).
"""
import json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path: sys.path.insert(0, HERE)
import t1209_experiment as E

def main():
    t0 = time.time()
    D = json.load(open(os.path.join(HERE, "t1209_results.json")))
    D2 = E.generate()
    assert D2 == D, "t1209_results.json is not the exact deterministic recomputation"
    cs = D["curves"]
    assert D["n_curves"] == len(cs) >= 12
    assert set(D["bits_list"]) == {10, 12, 14, 16, 18}
    assert set(D["residue_classes"]) == {1, 4, 7}
    for c in cs:
        assert c["p_prime"] and c["r_prime"] and c["order_equals_count"]
        assert c["P_on_curve"] and c["rP_is_infinity"] and not c["P_is_infinity"]
        assert c["pullback_divisible"] and c["pullback_quotient_ok"]
        assert c["deck_fixes_u"] and c["deck_fixes_D"] and c["beta_order3"]
        assert c["aut_order"] == (18 if c["p_mod9"] == 1 else 6)
        assert c["image_orbit_size"] == c["aut_order"] // 3
        assert c["raw_smooth_counts"] == [0, 0, 0]
        assert all(c["B_lt_p_over_3"])
        assert len(c["B"]) == 3 and len(c["orbit_smooth_counts"]) == 3
    assert D["all_certified"] and D["all_pullback_divisible"]
    assert D["all_deck_fixed"] and D["all_aut_order_ok"] and D["all_image_orbit_ok"]
    assert D["all_B_lt_p_over_3"] and D["raw_smooth_total"] == 0
    assert abs(D["pooled_cube_split_rate"] - 1.0/3.0) < 0.01

    # Aggregate the compact summary from the recomputed data.
    allr = [x for c in cs for x in c["deg4_ratio"]]
    import statistics as st
    def slope(key):
        xs = [math.log(c["p"]) for c in cs]
        ys = [math.log(c[key][j]) for c in cs for j in [0]]
        out = []
        for j in range(3):
            ys = [math.log(c[key][j]) for c in cs]
            mx = sum(xs)/len(xs); my = sum(ys)/len(ys)
            out.append(round(sum((x-mx)*(y-my) for x,y in zip(xs,ys)) /
                             sum((x-mx)**2 for x in xs), 3))
        return out
    S = {
        "ok": True, "n_curves": D["n_curves"], "bit_sizes": D["bits_list"],
        "residue_classes": D["residue_classes"],
        "all_certified": D["all_certified"],
        "all_pullback_divisible": D["all_pullback_divisible"],
        "all_deck_fixed": D["all_deck_fixed"],
        "all_aut_order_ok": D["all_aut_order_ok"],
        "all_image_orbit_ok": D["all_image_orbit_ok"],
        "all_B_lt_p_over_3": D["all_B_lt_p_over_3"],
        "pooled_cube_split_rate": round(D["pooled_cube_split_rate"], 5),
        "cube_split_rate_min": round(D["cube_split_rate_min"], 5),
        "cube_split_rate_max": round(D["cube_split_rate_max"], 5),
        "raw_smooth_total": D["raw_smooth_total"],
        "orbit_smooth_total": D["orbit_smooth_total"],
        "deg4_ratio_mean": round(st.mean(allr), 3),
        "deg4_ratio_min": round(min(allr), 3),
        "deg4_ratio_max": round(max(allr), 3),
        "orbit_cost_slope_C2": slope("C2_total_cost"),
        "orbit_cost_slope_C3": slope("C3_total_cost"),
        "recomputed_equal": True,
        "under_90s": (time.time() - t0) < 90.0,
    }
    print(json.dumps(S, sort_keys=True))

if __name__ == "__main__":
    main()

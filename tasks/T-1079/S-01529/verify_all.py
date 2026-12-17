#!/usr/bin/env python3
"""T-1079 final assembly verifier: replay the three verified R18.2 child results.

Runs, in separate subprocesses and own subdirectories:
  t1088/verify_t1088.py  (S-01508)  r=5 strong models, M=1,2,3
  t1089/verify_t1089.py  (S-01499)  r=5,7,11 strong M=2 and W1/W2 weak tables
  t1090/verify_t1090.py  (S-01500)  comparison bounds and combined 20+20 tables

Pure Python standard library. Prints one ECDLP_RESULT_JSON summary line.
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = [
    ("t1088", "verify_t1088.py", "r5"),
    ("t1089", "verify_t1089.py", "ext"),
    ("t1090", "verify_t1090.py", "bounds"),
]


def parse_result(stdout):
    for line in reversed(stdout.splitlines()):
        line = line.strip()
        if line.startswith("ECDLP_RESULT_JSON:"):
            return json.loads(line.split(":", 1)[1].strip())
    for line in reversed(stdout.splitlines()):
        line = line.strip()
        if line:
            return json.loads(line)
    raise ValueError("no JSON result line in child output")


def main():
    t0 = time.time()
    outs = {}
    for subdir, script, key in STEPS:
        cwd = os.path.join(HERE, subdir)
        s0 = time.time()
        proc = subprocess.run([sys.executable, script], cwd=cwd,
                              capture_output=True, text=True, timeout=180)
        if proc.returncode != 0:
            sys.stderr.write(proc.stdout[-4000:] + "\n" + proc.stderr[-4000:] + "\n")
            raise SystemExit("child %s/%s exited %d" % (subdir, script, proc.returncode))
        outs[key] = parse_result(proc.stdout)
        sys.stderr.write("[verify_all] %s ok in %.2fs\n" % (key, time.time() - s0))

    r5 = outs["r5"]
    ext = outs["ext"]
    bounds = outs["bounds"]

    # t1088: all 30 R18.2a cells plus M=1 formula, via two DPs + strategy replay.
    assert r5.get("ok") is True
    assert r5["all_30_cells_two_routes_exact"] is True
    assert r5["all_brute_checks_matched"] is True
    assert r5["all_pruning_checks_matched"] is True
    assert r5["strategy_replays_verified"] == 30
    assert r5["m1_formula_verified_r5_r7_r11"] is True
    assert r5["guess_M2"] == [5, 14, 25, 25, 25]
    assert r5["single_M3"] == [1, 15, 117, 125, 125]

    # t1089: exact strong M=2 rows and all W1/W2 weak rows, plus the one honest LB.
    assert ext.get("ok") is True
    assert ext["m1_sanity_cells"] == 15
    assert ext["strong_exact_cells"] == 14
    assert ext["strong_lower_bound_cells"] == 1
    assert ext["strong_r5_M2"] == [5, 14, 25, 25, 25]
    assert ext["strong_r7_M2"] == [5, 14, 36, 49, 49]
    assert ext["strong_r11_M2"] == [5, 14, 36, 81, 118]
    assert ext["weak_W1_exact_cells"] == 20 and ext["weak_W2_exact_cells"] == 20
    assert ext["weak_W1_r5_M2"] == [5, 14, 24, 25, 25]
    assert ext["weak_W1_r7_M2"] == [5, 14, 30, 47, 49]
    assert ext["weak_W1_r11_M2"] == [5, 14, 30, 62, 103]
    assert ext["weak_W1_r5_M3"] == [15, 51, 114, 125, 125]
    assert ext["weak_W2_r11_M2"] == [5, 14, 36, 75, 113]
    assert ext["weak_W2_r5_M3"] == [15, 51, 120, 125, 125]

    # t1090: both 20-row master tables and the comparison/tightness counts.
    assert bounds.get("ok") is True
    assert bounds["strong_cells"] == 20 and bounds["weak_cells"] == 20
    assert bounds["strong_tight_B_rec_count"] == 7
    assert bounds["strong_tight_B_tight_count"] == 18
    assert bounds["weak_W1_tight_B_rec_count"] == 5
    assert bounds["weak_W1_tight_B_tight_count"] == 13
    assert bounds["r5_M3_strong"] == r5["guess_M3"] == [15, 51, 121, 125, 125]
    assert bounds["first_strict_strong_vs_B_rec"] == {"r": 5, "M": 2, "t": 0}
    assert bounds["first_strict_strong_vs_B_tight"] == {"r": 5, "M": 3, "t": 2}
    assert bounds["first_strict_W1_vs_B_tight"] == {"r": 5, "M": 2, "t": 2}

    elapsed = time.time() - t0
    assert elapsed < 60.0, "combined replay exceeded 60 s: %.2f" % elapsed
    summary = {
        "ok": True,
        "under_60s": True,
        "strong_cells": bounds["strong_cells"],
        "weak_cells": bounds["weak_cells"],
        "strong_exact_cells": 19,
        "strong_lower_bound_cells": 1,
        "strong_r5_M2": ext["strong_r5_M2"],
        "strong_r7_M2": ext["strong_r7_M2"],
        "strong_r11_M2": ext["strong_r11_M2"],
        "strong_r5_M3": bounds["r5_M3_strong"],
        "weak_W1_r5_M2": ext["weak_W1_r5_M2"],
        "weak_W1_r7_M2": ext["weak_W1_r7_M2"],
        "weak_W1_r11_M2": ext["weak_W1_r11_M2"],
        "weak_W1_r5_M3": ext["weak_W1_r5_M3"],
        "weak_W2_r5_M2": [5, 14, 25, 25, 25],
        "weak_W2_r7_M2": [5, 14, 36, 49, 49],
        "weak_W2_r11_M2": ext["weak_W2_r11_M2"],
        "weak_W2_r5_M3": ext["weak_W2_r5_M3"],
        "strong_tight_B_rec_count": bounds["strong_tight_B_rec_count"],
        "strong_tight_B_tight_count": bounds["strong_tight_B_tight_count"],
        "weak_W1_tight_B_rec_count": bounds["weak_W1_tight_B_rec_count"],
        "weak_W1_tight_B_tight_count": bounds["weak_W1_tight_B_tight_count"],
        "first_strict_strong_vs_B_rec": bounds["first_strict_strong_vs_B_rec"],
        "first_strict_strong_vs_B_tight": bounds["first_strict_strong_vs_B_tight"],
        "first_strict_W1_vs_B_tight": bounds["first_strict_W1_vs_B_tight"],
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()

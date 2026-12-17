#!/usr/bin/env python3
"""T-1051 assembly verifier: replay the three verified child results from seeds.

Runs, in isolated child processes and their own directories:
  t1058/verify.py         exact lift construction (T-1058, S-01457)
  t1059/verify.py         exact Fraction xedni dependence census (T-1059, S-01466)
  t1060/verify_t1060.py   counting argument / replayed measurements (T-1060, S-01489)

No third-party packages. Prints a single ECDLP_RESULT_JSON summary line.
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = [
    ("t1058", "verify.py", "lift"),
    ("t1059", "verify.py", "census"),
    ("t1060", "verify_t1060.py", "counting"),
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

    lift = outs["lift"]
    census = outs["census"]
    counting = outs["counting"]

    assert lift.get("ok") is True
    assert lift["trials"] == 104 and lift["genuine_failures"] == 0
    assert lift["p_range"] == [293, 1048573] and lift["s_range"] == [2, 9]
    assert census.get("ok") is True
    assert census["cells"] == 40 and census["trials"] == 600
    assert census["vectors_checked"] == 474615
    assert census["relations_found"] == 0 and census["controls_ok"] is True
    assert counting.get("ok") is True
    assert counting["total_cells"] == 40 and counting["total_lifts"] == 600
    assert counting["total_tors_free_certified"] == 594
    assert counting["s2to5_tors_free_certified"] == 300
    assert counting["modp_cells_measured"] == 20 and counting["modp_lifts_measured"] == 300
    assert counting["thm1a_exact_checks"] == 100 and counting["duplication_bound_checks"] == 24

    elapsed = time.time() - t0
    assert elapsed < 60.0, "combined replay exceeded 60 s: %.2f" % elapsed
    summary = {
        "ok": True,
        "under_60s": True,
        "lift_trials": lift["trials"],
        "lift_genuine_failures": lift["genuine_failures"],
        "census_cells": census["cells"],
        "census_trials": census["trials"],
        "census_vectors_checked": census["vectors_checked"],
        "census_relations_found": census["relations_found"],
        "counting_cells": counting["total_cells"],
        "counting_lifts": counting["total_lifts"],
        "counting_torsion_free": counting["total_tors_free_certified"],
        "counting_thm1a_checks": counting["thm1a_exact_checks"],
        "counting_duplication_checks": counting["duplication_bound_checks"],
        "counting_modp_cells": counting["modp_cells_measured"],
        "counting_modp_lifts": counting["modp_lifts_measured"],
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()

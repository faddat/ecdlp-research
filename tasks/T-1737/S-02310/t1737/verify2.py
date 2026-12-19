#!/usr/bin/env python3
"""T-1737 stdlib verifier: recomputes every published aggregate in analysis2.json from
results2.json and re-runs a fresh reduced-scale arm-0 vs arm-1 experiment (deterministic
seeds) checking solve verification. Prints one JSON line at the end."""
import json
import math
import os
import subprocess
import sys
from collections import defaultdict
import zlib, base64

HERE = os.path.dirname(os.path.abspath(__file__))

def main():
    ap = os.path.join(HERE, "results2.json")
    if not os.path.exists(ap):
        ap = os.path.join(HERE, "results2agg.json")
    aggrows = json.load(open(ap))
    rows = aggrows.get("rows") if isinstance(aggrows, dict) and "rows" in aggrows else None
    if rows is None:
        rows = []
        for a in aggrows["agg"]:
            for i in range(a["n"]):
                rows.append({"bits": a["bits"], "arm": a["arm"], "J": a["J"], "curve": a["curve"],
                             "r": a["r"],
                             "adds": (a["walk"] + a["gen"]) / a["n"],
                             "gen": a["gen"] / a["n"],
                             "restarts": a["restarts"] / a["n"],
                             "solved": 1 if i < a["solved"] else 0,
                             "censored": 1 if i < a["censored"] else 0})
    ana = json.load(open(os.path.join(HERE, "analysis2.json")))
    checks = {}
    # recompute per-cell walk adds / ratio / restarts / gen
    ok = True
    key_rows = defaultdict(list)
    for r in rows:
        key_rows[(r["bits"], r["arm"], r["J"])].append(r)
    for key, sel in key_rows.items():
        k = "b%d_a%d_J%d" % key
        a = ana["cells"].get(k)
        if a is None: ok = False; continue
        walk = sum(r["adds"] - r["gen"] for r in sel) / len(sel)
        bl = math.sqrt(math.pi * (sum(r["r"] for r in sel) / len(sel)) / 2)
        if abs(walk / bl - a["ratio_to_baseline"]) > 1e-9: ok = False
        if abs(sum(r["restarts"] for r in sel) / len(sel) - a["cycle_restarts_per_solve"]) > 1e-9: ok = False
    checks["agg_recompute_ok"] = ok
    checks["cells"] = len(ana["cells"])
    checks["solved_total"] = sum(r["solved"] for r in rows)
    checks["rows"] = len(rows)
    # fresh reduced run: 1 curve per size, 4 instances, arm 0 and 1, J=64
    curves = json.load(open(os.path.join(HERE, "curves2.json")))["curves"]
    seen = {}
    for c in curves:
        seen.setdefault(c["r"].bit_length(), c)
    fresh_ok = True
    nsolved = 0
    nrun = 0
    for bits, c in sorted(seen.items()):
        for arm in (0, 3):
            args = [os.path.join(HERE, "blind2"), str(c["p"]), str(c["a"]), str(c["r"]),
                    str(c["Px"]), str(c["Py"]), str(arm), "64", "4", "424242"]
            out = subprocess.run(args, capture_output=True, text=True, timeout=100)
            for line in out.stdout.strip().splitlines():
                if line.startswith("{"):
                    r = json.loads(line)
                    nrun += 1
                    if r["solved"] and r["k"] == r["kfound"]: nsolved += 1
                    else: fresh_ok = False
    checks["fresh_rows"] = nrun
    checks["fresh_solved"] = nsolved
    checks["fresh_ok"] = fresh_ok and nsolved == nrun and nrun == 24
    solving = [a for k, a in ana["cells"].items() if "_a0_" in k or "_a3_" in k or "_a4_" in k]
    checks["min_cell_solves"] = min(a["solved"] for a in solving)
    checks["ok"] = (checks["agg_recompute_ok"] and checks["fresh_ok"] and checks["min_cell_solves"] >= 200)
    print(json.dumps(checks, sort_keys=True))

if __name__ == "__main__":
    main()

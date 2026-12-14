"""T-0832 verifier (strengthened).

Part A: check the results JSON is internally consistent:
  - 18 cells = 3 sizes x 6 values of m, each with 20 per-trial totals and 20/20 verified solves;
  - total_median == median(per_trial_totals), per_target_median == total_median / m;
  - the stored OLS slopes recompute from the cell medians.
Part B: re-run two cells from scratch (24-bit, m = 1 and m = 4, 3 trials each) and require
  every recovered scalar to pass [n]P == Q (mt_rho.trial checks this before counting a solve).
The script exits 1 and prints ok=false if any check fails.
"""
import json, math, sys, statistics
import mt_rho

def main():
    problems = []
    d = json.load(open("mt_rho_results.json"))
    cells = d["cells"]
    if len(cells) != 18: problems.append("cell count %d != 18" % len(cells))
    for c in cells:
        if c["trials"] != 20: problems.append("trials != 20 in %s/%s" % (c["bits"], c["m"]))
        if c["all_verified"] != 20: problems.append("not all verified in %s/%s" % (c["bits"], c["m"]))
        pt = c["per_trial_totals"]
        if len(pt) != 20: problems.append("per_trial_totals len in %s/%s" % (c["bits"], c["m"]))
        if abs(statistics.median(pt) - c["total_median"]) > 1e-6: problems.append("median mismatch %s/%s" % (c["bits"], c["m"]))
        if abs(c["total_median"] / c["m"] - c["per_target_median"]) > 1e-6: problems.append("per-target mismatch %s/%s" % (c["bits"], c["m"]))
    for bits in d["sizes"]:
        cs = sorted([c for c in cells if c["bits"] == bits], key=lambda c: c["m"])
        xs = [math.log(c["m"]) for c in cs]; ys = [math.log(c["per_target_median"]) for c in cs]
        n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
        sxx = sum((x-mx)**2 for x in xs); sxy = sum((x-mx)*(y-my) for x, y in zip(xs, ys))
        slope = sxy/sxx
        stored = d["slopes"][str(bits)]["slope"] if isinstance(d["slopes"][str(bits)], dict) else d["slopes"][str(bits)]
        if abs(slope - stored) > 1e-9: problems.append("slope mismatch at %d bits" % bits)
    # Part B: rerun two cells from scratch with full verification inside trial()
    mt_rho.prepare()
    reruns = []
    for bits, m in ((24, 1), (24, 4)):
        for t in range(3):
            r = mt_rho.trial((bits, m, t, mt_rho.CURVES[bits]))
            ok = r["solved"] == r["want"]
            reruns.append({"bits": bits, "m": m, "solved": r["solved"], "want": r["want"], "ok": ok})
            if not ok: problems.append("rerun failed %s/%s trial %d" % (bits, m, t))
    out = {"ok": len(problems) == 0, "cells": len(cells), "reruns": reruns, "problems": problems[:5]}
    print("ECDLP_RESULT_JSON: " + json.dumps(out))
    sys.exit(0 if out["ok"] else 1)

if __name__ == "__main__":
    main()

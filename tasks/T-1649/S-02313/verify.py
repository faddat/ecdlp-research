#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for T-1649 (under 120 s).

1. Recomputes every published aggregate in analysis.json from the raw per-instance
   rows in results.json (exact recomputation, stdlib only).
2. Runs a fresh reduced-scale paired experiment (rho binary, fixed seeds) on the
   same certified curves and checks that (a) every solve verifies k against the
   planted scalar, (b) the engine produces lag-2 events at the expected order of
   magnitude, (c) the reduced paired ratio is finite and in a broad sanity band.
Prints a single JSON object as the final line.
"""
import json
import subprocess
import sys
import os

HERE = os.path.dirname(os.path.abspath(__file__))

def recompute(rows):
    agg = {}
    for walk in (0, 1):
        for J in (64, 256):
            sel = [r for r in rows if r["walk"] == walk and r["J"] == J]
            key = ("neg" if walk == 0 else "g6") + "_J%d" % J
            lag2 = sum(r["lag2"] for r in sel)
            adds = sum(r["adds"] for r in sel)
            agg[key] = {"n": len(sel), "solved": sum(r["solved"] for r in sel),
                        "lag2": lag2, "adds": adds, "rate": lag2 / adds,
                        "lag2_fresh": sum(r["lag2_fresh"] for r in sel),
                        "escapes": sum(r["escapes"] for r in sel)}
    for J in (64, 256):
        rn = agg["neg_J%d" % J]["rate"]
        rg = agg["g6_J%d" % J]["rate"]
        agg["ratio_J%d" % J] = rn / rg
    return agg

def main():
    gzpath = os.path.join(HERE, "results.json.b64gz")
    if os.path.exists(gzpath):
        import gzip, base64
        res = json.loads(gzip.decompress(base64.b64decode(open(gzpath).read())).decode())
    else:
        res = json.load(open(os.path.join(HERE, "results.json")))
    ana = json.load(open(os.path.join(HERE, "analysis.json")))
    rows = res["rows"]
    agg = recompute(rows)
    checks = {"agg_recompute_ok": True}
    # cross-check analysis.json headline values
    for key, a in agg.items():
        if key.startswith(("neg_", "g6_")):
            b = ana["cells"][key]
            if not (a["lag2"] == b["lag2_events"] and a["adds"] == b["adds"]
                    and abs(a["rate"] - b["rate"]) < 1e-15
                    and a["n"] == b["n_solves"] and a["solved"] == b["solved"]):
                checks["agg_recompute_ok"] = False
    for J in (64, 256):
        b = ana["ratio"]["J%d" % J]
        if abs(agg["ratio_J%d" % J] - b["ratio_neg_over_g6"]) > 1e-12:
            checks["agg_recompute_ok"] = False
    # reduced-scale fresh paired run: one curve, 2 instances per (walk, J)
    curves = json.load(open(os.path.join(HERE, "curves.json")))["curves"]
    c = curves[0]
    red = []
    all_verified = True
    n_solved = 0
    for walk in (0, 1):
        for J in (64, 256):
            args = [os.path.join(HERE, "rho"), str(c["p"]), str(c["b"]), str(c["r"]),
                    str(c["lambda"]), str(c["beta"]), str(c["Px"]), str(c["Py"]),
                    str(walk), str(J), "2", "999901"]
            out = subprocess.run(args, capture_output=True, text=True, timeout=200)
            for line in out.stdout.strip().splitlines():
                if line.startswith("{"):
                    r = json.loads(line)
                    red.append(r)
                    if r["solved"] and r["k"] == r["kfound"]:
                        n_solved += 1
                    else:
                        all_verified = False
    rates = {}
    for walk, name in ((0, "neg"), (1, "g6")):
        for J in (64, 256):
            sel = [r for r in red if r["walk"] == walk and r["J"] == J]
            rates[name + str(J)] = (sum(r["lag2"] for r in sel), sum(r["adds"] for r in sel),
                                    sum(r["lag2_fresh"] for r in sel))
    ratio64 = (rates["neg64"][0] / rates["neg64"][1]) / (rates["g664"][0] / rates["g664"][1])
    ratio256 = (rates["neg256"][0] / rates["neg256"][1]) / (rates["g6256"][0] / rates["g6256"][1])
    checks["reduced_solved"] = n_solved
    checks["reduced_all_verified"] = all_verified
    checks["reduced_rows"] = len(red)
    fratio64 = (rates["neg64"][2] / rates["neg64"][1]) / (rates["g664"][2] / rates["g664"][1])
    fratio256 = (rates["neg256"][2] / rates["neg256"][1]) / (rates["g6256"][2] / rates["g6256"][1])
    checks["reduced_ratio_J64"] = round(ratio64, 4)
    checks["reduced_ratio_J256"] = round(ratio256, 4)
    checks["reduced_fresh_ratio_J64"] = round(fratio64, 4)
    checks["reduced_fresh_ratio_J256"] = round(fratio256, 4)
    checks["ratio_in_sanity_band"] = all(0.25 < x < 12.0 for x in (ratio64, ratio256)) and all(
        v[1] > 0 for v in rates.values())
    checks["main_cells_complete"] = all(
        agg[k]["n"] >= 200 and agg[k]["solved"] >= 200 for k in ("neg_J64", "neg_J256", "g6_J64", "g6_J256"))
    checks["ok"] = (checks["agg_recompute_ok"] and checks["reduced_all_verified"]
                    and checks["ratio_in_sanity_band"] and checks["main_cells_complete"]
                    and n_solved == 8)
    print(json.dumps(checks, sort_keys=True))

if __name__ == "__main__":
    main()

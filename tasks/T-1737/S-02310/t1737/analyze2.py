#!/usr/bin/env python3
"""T-1737 analysis: additions ratio vs sqrt(pi r/2) per (bits, arm, J), cycle-restart rates,
jump-table generation cost, bootstrap CIs (clusters = curves), paired arm-vs-random verdicts.
Pure stdlib."""
import json
import math
import random
from collections import defaultdict

B = 20000

def main():
    res = json.load(open("results2.json"))
    rows = res["rows"]
    agg = {}
    key_to_rows = defaultdict(list)
    for r in rows:
        key_to_rows[(r["bits"], r["arm"], r["J"])].append(r)
    for key, sel in sorted(key_to_rows.items()):
        walk = sum(r["adds"] - r["gen"] for r in sel)
        n = len(sel)
        sq = sum(r["r"] for r in sel) / n
        baseline = math.sqrt(math.pi * sq / 2)
        clusters = defaultdict(lambda: [0, 0, 0, 0, 0])  # walk adds, count, restarts, gen, r
        for r in sel:
            cc = clusters[r["curve"]]
            cc[0] += r["adds"] - r["gen"]; cc[1] += 1; cc[2] += r["restarts"]
            cc[3] += r["gen"]; cc[4] = r["r"]
        cl = list(clusters.values())
        mean_ratio = (walk / n) / baseline
        rng = random.Random(987000 + key[0] * 100 + key[1] * 10 + int(math.log2(key[2])))
        vals = []
        for _ in range(B):
            pick = [cl[rng.randrange(len(cl))] for _ in range(len(cl))]
            m = sum(x[0] for x in pick) / max(1, sum(x[1] for x in pick))
            bl = math.sqrt(math.pi * (sum(x[4] for x in pick) / len(pick)) / 2)
            vals.append(m / bl)
        vals.sort()
        agg["b%d_a%d_J%d" % key] = {
            "n": n, "solved": sum(r["solved"] for r in sel),
            "censored": sum(r["censored"] for r in sel),
            "walk_adds_mean": walk / n,
            "ratio_to_baseline": mean_ratio,
            "CI95": [vals[int(0.025 * B)], vals[int(0.975 * B)]],
            "cycle_restarts_per_solve": sum(r["restarts"] for r in sel) / n,
            "gen_adds_mean": sum(r["gen"] for r in sel) / n,
        }
    out = {"cells": agg, "paired": {}}
    # paired arm-vs-random per (bits, J)
    for bits in (24, 28, 32):
        for J in (16, 64, 256):
            r0 = agg["b%d_a0_J%d" % (bits, J)]
            entry = {}
            for arm in (1, 2, 3, 4):
                ka = "b%d_a%d_J%d" % (bits, arm, J)
                if ka in agg:
                    ra = agg[ka]
                    entry["arm%d_ratio_vs_random" % arm] = ra["ratio_to_baseline"] / r0["ratio_to_baseline"]
                    entry["arm%d_solved" % arm] = ra["solved"]
            out["paired"]["b%d_J%d" % (bits, J)] = entry
    json.dump(out, open("analysis2.json", "w"), indent=1)
    for key, a in sorted(agg.items()):
        print("%s: n=%d solved=%d ratio=%.3f CI=[%.3f,%.3f] restarts/solve=%.2f gen=%d"
              % (key, a["n"], a["solved"], a["ratio_to_baseline"], a["CI95"][0], a["CI95"][1],
                 a["cycle_restarts_per_solve"], a["gen_adds_mean"]))

if __name__ == "__main__":
    main()

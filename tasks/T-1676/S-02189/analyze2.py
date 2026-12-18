#!/usr/bin/env python3
"""T-1676 analysis: fit geometric-retry model y = c/(1-exp(-t)) and alternative y = c'/t
per size; report residuals, bootstrap CIs, census mechanism, verdict."""
import json
import math
import random
import statistics

raw = json.load(open("results2_raw.json"))
out = {"model_tested": "y = c/(1-exp(-t)), t = theta*sqrt(r)",
       "alternative": "y = c'/t (pure geometric wait)",
       "per_size": {}, "cells": []}

for cell in raw["cells"]:
    c = {k: cell[k] for k in ("bits", "DB", "t", "n_ok", "censored", "A_over_sqrtr",
                              "mean_cap_restarts", "mean_self_restarts",
                              "mean_own_dps", "mean_table")}
    c["census"] = {k: cell["census"][k] for k in ("completed", "median_tail",
                                                  "median_period", "dp_free_fraction",
                                                  "mean_cycle_dps")}
    out["cells"].append(c)

B = 2000
for bits in (20, 24):
    cells = [x for x in raw["cells"] if x["bits"] == bits
             and x["A_over_sqrtr"] is not None and x["n_ok"] >= 30]
    if not cells:
        continue
    res = {}
    for name, fn in (("geom", lambda t: 1.0 / (1.0 - math.exp(-t))),
                     ("inv", lambda t: 1.0 / t)):
        cands = [(x["A_over_sqrtr"], fn(x["t"])) for x in cells]
        c = sum(y * m for y, m in cands) / sum(m * m for y, m in cands)
        resid = [y - c * m for y, m in cands]
        ss_res = sum(r * r for r in resid)
        my = statistics.mean([y for y, _ in cands])
        ss_tot = sum((y - my) ** 2 for y, _ in cands)
        rng = random.Random(987654 + bits)
        boots = []
        n = len(cands)
        for _ in range(B):
            idx = [rng.randrange(n) for _ in range(n)]
            cc = [(cands[i][0], fn(cands[i][1])) for i in idx]
            num = sum(y * m for y, m in cc)
            den = sum(m * m for y, m in cc)
            boots.append(num / den if den else 0.0)
        boots.sort()
        res[name] = {"c": round(c, 3),
                     "ci95": [round(boots[int(0.025 * B)], 3),
                              round(boots[int(0.975 * B) - 1], 3)],
                     "r2": round(1 - ss_res / ss_tot, 4) if ss_tot else 1.0,
                     "residuals": [round(r, 2) for r in resid]}
    # census: DP-free fraction vs t and cost jump
    cens = [(x["t"], x["census"]["dp_free_fraction"], x["A_over_sqrtr"])
            for x in raw["cells"] if x["bits"] == bits and x["census"]["completed"]]
    res["census_table"] = [(round(t, 3), frac, round(y, 2)) for t, frac, y in cens]
    out["per_size"][str(bits)] = res
print(json.dumps(out, indent=1))
json.dump(out, open("analysis2.json", "w"), indent=1)

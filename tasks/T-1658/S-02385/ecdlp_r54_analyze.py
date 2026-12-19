#!/usr/bin/env python3
"""T-1658 analysis: DP-density constant sweep.

Reads records JSON, produces per-cell tables:
- additions/sqrt(r/6) median+mean, cluster-bootstrap 95% CI over curves
- ratio to c0 = 3200 (paired, same instances)
- cap restarts per solve, cycle events per 1e5 additions by lag
- censored count
Writes analysis JSON.
"""
import json, math, random, sys

def boot_ci(vals_by_curve, stat, B=2000, seed=1234):
    rng = random.Random(seed)
    keys = list(vals_by_curve.keys())
    stats = []
    n = sum(len(v) for v in vals_by_curve.values())
    for _ in range(B):
        pool = []
        for _ in keys:
            pool.extend(vals_by_curve[rng.choice(keys)])
        pool.sort()
        if stat == "median":
            stats.append(pool[len(pool)//2])
        else:
            stats.append(sum(pool)/len(pool))
    stats.sort()
    return stats[int(0.025*B)], stats[int(0.975*B)]

def main():
    recs = json.load(open(sys.argv[1]))
    out = []
    cells = {}
    for r in recs:
        key = (r["k"], r["c0"], r["cap"]) if "cap" in r else (r["k"], r["c0"])
        cells.setdefault(key, []).append(r)
    # baseline per size (c0=3200)
    base = {}
    for (k, c0), rs in cells.items():
        if c0 == 3200:
            solved = [x for x in rs if x["solved"]]
            base[k] = {x["inst_id"]: x["adds"]/math.sqrt(x["r"]/6) for x in solved}
    for (k, c0), rs in sorted(cells.items()):
        solved = [x for x in rs if x["solved"]]
        costs = {x["inst_id"]: x["adds"]/math.sqrt(x["r"]/6) for x in solved}
        by_curve = {}
        for x in solved:
            cid = x["inst_id"].rsplit(":", 1)[0]
            by_curve.setdefault(cid, []).append(costs[x["inst_id"]])
        med = sorted(costs.values())[len(costs)//2] if costs else None
        mean = sum(costs.values())/len(costs) if costs else None
        lo, hi = boot_ci(by_curve, "median") if costs else (None, None)
        ratios = []
        for iid, c in costs.items():
            if iid in base.get(k, {}):
                ratios.append(c / base[k][iid])
        ratios.sort()
        med_ratio = ratios[len(ratios)//2] if ratios else None
        total_adds = sum(x["adds"] for x in rs)
        cyc = sum(sum(x["cyc"]) for x in rs)
        out.append({
            "k": k, "c0": c0, "n": len(rs), "solved": len(solved),
            "censored": len(rs) - len(solved),
            "median_cost": round(med, 4) if med is not None else None,
            "mean_cost": round(mean, 4) if mean is not None else None,
            "ci95_median": [round(lo, 4), round(hi, 4)],
            "ratio_to_3200_median": round(med_ratio, 3) if med_ratio is not None else None,
            "cap_restarts_per_solve": round(sum(x["cap_events"] for x in rs)/len(rs), 2),
            "cycle_events_per_1e5_adds_by_lag": [
                round(1e5 * sum(x["cyc"][i] for x in rs)/max(1, total_adds), 3) for i in range(3)],
        })
    print(json.dumps(out, indent=1))
    with open(sys.argv[1] + ".analysis.json", "w") as f:
        json.dump({"cells": out}, f, indent=1)

main()

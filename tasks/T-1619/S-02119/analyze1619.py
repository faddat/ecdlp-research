#!/usr/bin/env python3
"""T-1619 analysis: fit A/sqrt(r) = c0*(1 + alpha*theta*sqrt(r)) per size,
paired cluster bootstrap 95% CIs, predicted-vs-measured knee, table stats."""
import json, math, random, sys
from collections import defaultdict

def fit(y, x):
    n = len(y)
    mx = sum(x)/n; my = sum(y)/n
    sxx = sum((a-mx)**2 for a in x); sxy = sum((a-mx)*(b-my) for a,b in zip(x,y))
    s = sxy/sxx
    c0 = my - s*mx
    return c0, s/c0

def main(path):
    d = json.load(open(path))
    metas = d["metas"]; rows = d["rows"]; dbs = d["dbs"]
    # per (bits, inst) vector over DBs, solved only; instance usable only if solved in ALL DBs (paired)
    byinst = defaultdict(dict)
    for row in rows:
        if row.get("capped"): continue
        byinst[(row["bits"], row["inst"])][row["DB"]] = row
    rng = random.Random(1619)
    out = {}
    for bits_s, m in metas.items():
        bits = int(bits_s); r = int(m["r"]); sq = math.isqrt(r)
        insts = [v for (b, i), v in byinst.items() if b == bits and len(v) == len(dbs)]
        # paired data
        def cell_stats(vectors):
            means = {db: sum(v[db]["adds"] for v in vectors)/len(vectors)/sq for db in dbs}
            tabs  = {db: sum(v[db]["table"] for v in vectors)/len(vectors) for db in dbs}
            use   = {db: sum(v[db]["useless"] for v in vectors) for db in dbs}
            cyc   = {db: sum(v[db]["cycles"] for v in vectors) for db in dbs}
            res   = {db: sum(v[db]["restarts"] for v in vectors) for db in dbs}
            return means, tabs, use, cyc, res
        means, tabs, use, cyc, res = cell_stats(insts)
        base_db = min(dbs)   # densest DP
        # fit on per-instance means (paired)
        xvals = [(2.0**-db)*sq for db in dbs]
        # weighted per-instance fit: y_i(db)=adds/sq
        yv, xv = [], []
        for v in insts:
            for db in dbs:
                yv.append(v[db]["adds"]/sq); xv.append((2.0**-db)*sq)
        c0, alpha = fit(yv, xv)
        # bootstrap: resample instances
        B = 2000
        c0s, alphas, ratios = [], [], {db: [] for db in dbs}
        n = len(insts)
        for b in range(B):
            sample = [insts[rng.randrange(n)] for _ in range(n)]
            ys, xs = [], []
            for v in sample:
                for db in dbs:
                    ys.append(v[db]["adds"]/sq); xs.append((2.0**-db)*sq)
            try:
                c0b, alb = fit(ys, xs)
                c0s.append(c0b); alphas.append(alb)
            except ZeroDivisionError:
                continue
            mb = {db: sum(v[db]["adds"] for v in sample)/n/sq for db in dbs}
            for db in dbs:
                ratios[db].append(mb[db]/mb[base_db])
        def ci(a):
            a = sorted(a); return (a[int(0.025*len(a))], a[int(0.975*len(a))-1])
        out[str(bits)] = {
            "r": r, "n_paired_instances": len(insts),
            "means_adds_over_sqr": {str(db): means[db] for db in dbs},
            "ratio_vs_densest": {str(db): means[db]/means[base_db] for db in dbs},
            "ratio_ci95": {str(db): ci(ratios[db]) for db in dbs},
            "mean_table_size": {str(db): tabs[db] for db in dbs},
            "useless_total": {str(db): use[db] for db in dbs},
            "cycles_total": {str(db): cyc[db] for db in dbs},
            "restarts_total": {str(db): res[db] for db in dbs},
            "fit_c0": c0, "fit_alpha": alpha,
            "fit_alpha_ci95": ci(alphas),
        }
    json.dump(out, open("analysis1619.json", "w"), indent=1)
    for bits_s, o in out.items():
        print(f"== bits={bits_s} (r={o['r']}, paired n={o['n_paired_instances']}) ==")
        print(" adds/sqrt(r):", {k: round(v,4) for k,v in o["means_adds_over_sqr"].items()})
        print(" ratio vs DB=%d:" % min(dbs), {k: round(v,4) for k,v in o["ratio_vs_densest"].items()})
        print(" alpha=%.4f CI95=%s" % (o["fit_alpha"], tuple(round(a,4) for a in o["fit_alpha_ci95"])))
        print(" table:", {k: round(v) for k,v in o["mean_table_size"].items()})

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv)>1 else "results1619.json")

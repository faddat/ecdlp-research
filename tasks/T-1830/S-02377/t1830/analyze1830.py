#!/usr/bin/env python3
"""T-1830 analysis: within vs cross-coset classification, relations-to-rank-m growth law.
Pure stdlib. Reads results1830.tsv (one JSON per session)."""
import json, math, statistics, random
from collections import defaultdict
rows=[json.loads(l) for l in open('results1830.tsv')]
pass  # ok=0 marks rank-deficient-at-cap sessions; for m=1 they are structural (disjoint cosets)
cells=defaultdict(list)
for r in rows: cells[(r['bits'], r['m'])].append(r)
out={"sessions": len(rows), "cells": {}}
H=lambda m: sum(1.0/k for k in range(1, m+1))
for (bits,m), sel in sorted(cells.items()):
    indep=[r['indep'] for r in sel]
    rel=[r['relations'] for r in sel]
    use=[r['useless'] for r in sel]
    solved=[r for r in sel if r['rank']>=m]
    cens=[r for r in sel if r['rank']<m]
    med=statistics.median(indep)
    mean=statistics.mean(indep)
    # cluster bootstrap over curves for median indep
    cl=defaultdict(list)
    for r in sel: cl[r['curve']].append(r['indep'])
    cls=list(cl.values())
    rng=random.Random(1830000+bits*10+m)
    meds=[]
    for _ in range(3000):
        pick=[cls[rng.randrange(len(cls))] for _ in cls]
        meds.append(statistics.median([x for c in pick for x in c]))
    meds.sort()
    # within:cross ratio per session, geometric mean across sessions
    wr=[ ((r['useless']+1)/r['indep']) if r['indep']>0 else None for r in sel]
    wr=[x for x in wr if x is not None]
    wm=math.exp(statistics.mean(math.log(x) for x in wr)) if wr else float('inf')
    # fits on solved sessions: indep_to_rank_m (should be exactly m) and total collisions to rank m
    tot=[r['relations'] for r in solved]
    # power-law fit: log(indep) vs log(m) over cells using medians
    out["cells"]["b%d_m%d"%(bits,m)]={
        "n": len(sel), "solved": len(solved), "censored": len(cens),
        "indep_median": med, "indep_mean": round(mean,1),
        "indep_CI": [meds[75], meds[2924]],
        "m": m,
        "mHm": round(m*H(max(m,1)),1),
        "m2_half": round(m*m/2.0,1),
        "within_cross_ratio_geo_add1": round(wm,1),
        "tot_collisions_median": statistics.median(tot) if tot else None,
        "useless_share": round(statistics.mean(use)/max(statistics.mean(rel),1), 4),
    }
# power-law fit on medians (log indep vs log m) per size
for bits in (24,28,32):
    pts=[(m, out["cells"]["b%d_m%d"%(bits,m)]["indep_median"]) for m in (2,4,8,16,32,64)
         if "b%d_m%d"%(bits,m) in out["cells"] and out["cells"]["b%d_m%d"%(bits,m)]["indep_median"]>0]
    n=len(pts)
    if n < 3: continue
    sx=sum(math.log(m) for m,_ in pts); sy=sum(math.log(v) for _,v in pts)
    sxx=sum(math.log(m)**2 for m,_ in pts); sxy=sum(math.log(m)*math.log(v) for m,v in pts)
    slope=(n*sxy-sx*sy)/(n*sxx-sx*sx)
    out["power_law_slope_b%d"%bits]=round(slope,4)
json.dump(out, open('analysis1830.json','w'), indent=1)
for k,v in sorted(out["cells"].items()):
    print(k, "n=%d solved=%d cens=%d indep_med=%s mHm=%s m2/2=%s within:cross=%s"%(
        v["n"], v["solved"], v["censored"], v["indep_median"], v["mHm"], v["m2_half"], v.get("within_cross_ratio_geo_add1")))
print("power-law slopes:", {k:v for k,v in out.items() if k.startswith('power')})

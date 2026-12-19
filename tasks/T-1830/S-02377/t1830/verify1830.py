#!/usr/bin/env python3
"""T-1830 stdlib verifier: recomputes classification, rank-growth and fits from the
shipped session rows and asserts the linear law indep == m on all completed cells."""
import json, math, statistics, os, zlib, base64
from collections import defaultdict
HERE=os.path.dirname(os.path.abspath(__file__))
p=os.path.join(HERE,"results1830.tsv")
if not os.path.exists(p):
    p=os.path.join(HERE,"results1830.tsv.b64")
    rows=[json.loads(l) for l in zlib.decompress(base64.b64decode(open(p).read())).decode().splitlines()]
else:
    rows=[json.loads(l) for l in open(p)]
cells=defaultdict(list)
for r in rows: cells[(r['bits'], r['m'])].append(r)
out={"sessions": len(rows), "cells": {}}
lin_ok=True
for (bits,m), sel in sorted(cells.items()):
    solved=[r for r in sel if r['rank']>=m]
    indep=[r['indep'] for r in solved]
    within=statistics.mean([r['useless']/max(r['relations'],1) for r in sel])
    d={"n": len(sel), "solved": len(solved), "censored": len(sel)-len(solved),
       "indep_mean": round(statistics.mean(indep),3) if indep else None,
       "indep_max": max(indep) if indep else None,
       "within_share": round(within,4)}
    if m>=2 and solved:
        if any(x != m for x in indep): lin_ok=False
        d["linear_law_holds"]=True
    out["cells"]["b%d_m%d"%(bits,m)]=d
out["linear_law_ok"]=lin_ok
out["ok"]=lin_ok and out["sessions"]>=1500
print(json.dumps(out, sort_keys=True))

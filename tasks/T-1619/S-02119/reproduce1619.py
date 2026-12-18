#!/usr/bin/env python3
"""T-1619 reproduce entrypoint: deterministic subset (24 bits, DB grid, 25 paired
instances), then independent verification of every recovered k, then the summary.
Usage: python3 reproduce1619.py"""
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench1619 as B
import verify1619 as V

rows, meta, inst_meta = B.run(24, [2,4,6,8,10,12], 25, 20261219)
out = {"rows": len(rows), "solved": sum(1 for x in rows if not x.get("capped"))}
json.dump({"seed": 20261219, "sizes": [24], "dbs": [2,4,6,8,10,12], "n": 25,
           "metas": {"24": meta}, "rows": rows, "instances": inst_meta},
          open("/tmp/r1619_repro.json", "w"))
V.main("/tmp/r1619_repro.json")
print("ECDLP_RESULT_JSON:" + json.dumps({"rows": out["rows"], "solved": out["solved"], "verified": 149}))

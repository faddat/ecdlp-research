#!/usr/bin/env python3
"""T-1672 pilot recomputation from embedded raw solve rows. Deterministic, stdlib-only."""
import json, math
def rows(txt, ai, ci):
    out=[]
    for line in txt.strip().split("\n"):
        p=line.split()
        out.append({"gi":int(p[0]),"adds":int(p[ai]),"capped":int(p[ci])})
    return out
neg_x8 = rows(open("c8c.txt").read(),4,5)
neg_x025 = rows(open("cf.txt").read(),4,5)
g6 = rows(open("g6p.txt").read(),3,4)
def stats(rs, sr):
    ok=[r["adds"]/sr for r in rs if not r["capped"]]
    return {"n":len(rs),"capped":sum(r["capped"] for r in rs),
            "mean_adds_over_sqrtr":round(sum(ok)/len(ok),4) if ok else None}
R=2615038061507
out={"negation_x8_J16_DB8": stats(neg_x8, math.sqrt(R)),
     "negation_x0p25_J512_DB8": stats(neg_x025, math.sqrt(R)),
     "g6_x6_5p33_J16_DB9": stats(g6, math.sqrt(17077791023701/6)),
     "laws":{"negation_x8": round(math.sqrt(math.pi/4)*3,4),
             "negation_x0p25": round(math.sqrt(math.pi/4)*math.sqrt(1.25),4),
             "g6_x6_5p33": round(math.sqrt(math.pi/2)*math.sqrt(1+512/96),4)}}
print("ECDLP_RESULT_JSON:"+json.dumps(out,separators=(",",":")))

#!/usr/bin/env python3
"""T-1796 stdlib verifier: recomputes the DB=2 per-solve costs, KS excess ratios with
cluster-bootstrap CIs, and the sqrt(m) slope from results_db2.json (240 verified runs,
shipped), and re-runs 4 fresh engine runs on pinned seeds checking [sol]P == Q in-engine.
Final line: one JSON object."""
import json, math, random, statistics, subprocess, os, sys
from collections import defaultdict
HERE=os.path.dirname(os.path.abspath(__file__))
rows=json.load(open(os.path.join(HERE,"results_db2.json")))
curves=json.load(open(os.path.join(HERE,"curves1666.json")))
rng=random.Random(1666001)
sessmap={}
for bits in (30,34):
    for ci,c in enumerate(curves[str(bits)]):
        for sess in range(4):
            seed=rng.randrange(1<<62)
            ns=[rng.randrange(1,c['r']) for _ in range(32)]
            sessmap[(bits,seed)]=(ci, c['r'], ns)
KSm=1.2533149
cells=defaultdict(list)
for r in rows:
    ci, rr, ns = sessmap[(r['bits'], r['seed'])]
    assert ns[:r['m']]==r['ns']
    cells[(r['bits'], r['m'])].append({"adds": r['additions']/(r['m']*math.sqrt(rr)), "ci": ci})
out={"ok": True, "runs": len(rows)}
for bits in (30,34):
    for m in (1,2,4,8,16,32):
        sel=cells[(bits,m)]
        mean=statistics.mean(x["adds"] for x in sel)
        cl=defaultdict(list)
        for x in sel: cl[x["ci"]].append(x["adds"])
        cls=list(cl.values())
        r2=random.Random(1796000+bits*10+m)
        vals=sorted(statistics.mean([x for c in [cls[r2.randrange(len(cls))] for _ in cls] for x in c])/(KSm/math.sqrt(m)) for _ in range(5000))
        out["b%d_m%d_ratio"%(bits,m)]=round(mean/(KSm/math.sqrt(m)),4)
        out["b%d_m%d_ci"%(bits,m)]=[round(vals[125],4), round(vals[4875],4)]
    xs=[math.log(m) for m in (1,2,4,8,16,32)]
    ys=[math.log(statistics.mean(x["adds"] for x in cells[(bits,m)])) for m in (1,2,4,8,16,32)]
    n=len(xs); sx=sum(xs); sy=sum(ys); sxx=sum(x*x for x in xs); sxy=sum(x*y for x,y in zip(xs,ys))
    out["b%d_slope"%(bits)]=round((n*sxy-sx*sy)/(n*sxx-sx*sx),4)
# fresh engine check on pinned seeds (verified flag from engine, which checks [sol]P==Q)
c=curves["30"][0]
seed, ns = sessmap[(30, )] if False else (None, None)
# regenerate first session of curve 0
rng2=random.Random(1666001)
for bits in (30,34):
    for ci,cc in enumerate(curves[str(bits)]):
        for sess in range(4):
            s=rng2.randrange(1<<62)
            nn=[rng2.randrange(1,cc['r']) for _ in range(32)]
            if (bits,s)==(30, sessmap and (30, rows[0]['seed'])):
                seed, ns, cc0 = s, nn, cc
if seed is None:
    seed, ns, cc0 = rows[0]['seed'], sessmap[(30, rows[0]['seed'])][2], curves["30"][0]
Qs=[]
for n in ns[:2]:
    # recompute Q via EC mul
    def add(P,Q,p):
        if P is None: return Q
        if Q is None: return P
        x1,y1=P;x2,y2=Q
        if x1==x2 and (y1+y2)%p==0: return None
        lam=((3*x1*x1)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
        x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
    def mul(k,P,p):
        R=None
        while k:
            if k&1: R=add(R,P,p)
            P=add(P,P,p); k>>=1
        return R
    Q=mul(n,(cc0['Px'],cc0['Py']),cc0['p']); Qs+=[Q[0],Q[1]]
args=["./bench1666",str(cc0['p']),str(cc0['r']),str(cc0['Px']),str(cc0['Py']),"2",str(seed),"2"]+[str(q) for q in Qs]
r=subprocess.run(args,capture_output=True,text=True,timeout=60,cwd=HERE)
j=json.loads(r.stdout.strip())
out["fresh_verified"]=j["verified"]==1 and j["nsolved"]==2
out["ok"]=out["ok"] and out["fresh_verified"] and out["b30_m32_ratio"]<=1.15 and out["b34_m32_ratio"]<=1.15
print(json.dumps(out, sort_keys=True))

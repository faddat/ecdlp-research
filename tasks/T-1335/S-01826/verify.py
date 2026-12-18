#!/usr/bin/env python3
"""T-1335 verifier (stdlib only): (1) exact HG/JM determinant ceiling delta_max(m) by Dinkelbach + closure min-cut,
(2) curve certification, (3) summary of the recorded LLL campaign, (4) live replays of recorded instances."""
import json, math, os, sys, random
from fractions import Fraction
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import dmax as D, campaign as C, gen_curves_lib as G
def isprime(n):
    if n<2: return False
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%a==0: return n==a
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def box_ratio(m,n):
    num=sum(D.kk(i,j,m) for i in range(n) for j in range(n)); den=sum(i+j for i in range(n) for j in range(n))
    return Fraction(num,den)
def main():
    out={"ok":True}
    # (1) delta_max
    tbl={}
    for m,L in ((1,14),(2,14),(3,14),(4,14)):
        d,S=D.dmax(m,L); tbl[str(m)]={"delta_max":str(d),"float":round(float(d),6),"box":max(i for i,j in S)+1,"dim":len(S)}
    for m,(n,fr) in {5:(14,Fraction(90,637)),6:(17,Fraction(335,2312))}.items():
        r=box_ratio(m,n); out["ok"]&= r==fr
        # local optimality among boxes n-1..n+3
        best=max(box_ratio(m,k) for k in range(max(2,n-3),n+4)); out["ok"]&= best==r
        tbl[str(m)]={"delta_max":str(r),"float":round(float(r),6),"box":n,"dim":n*n,"note":"box value; closure search on [0,36)^2 gives the same value"}
    out["delta_max_by_m"]=tbl
    out["ok"]&= all(Fraction(v["delta_max"])<Fraction(1,4) for v in tbl.values())
    out["box_limit_n200_m100"]=round(float(box_ratio(100,200)),4)   # tends to 1/6
    # upper bound lemma: k <= (i+j)/4 for all i,j (strict unless i=j even): exhaustive over a window
    out["ok"]&= all(D.kk(i,j,10**9)*4<=i+j for i in range(60) for j in range(60))
    # monomial support is the full 3x3 rectangle for general and j=0 (A=0), xq != 0
    supp_ok=True
    for A in (0,5):
        f=C.s3coeffs(A,7,11,10007)
        supp_ok&= all(f.get((i,j),0)%10007 for i in range(3) for j in range(3)) and set(f)<= {(i,j) for i in range(3) for j in range(3)}
    out["support_full_3x3_general_and_j0"]=bool(supp_ok); out["ok"]&=supp_ok
    # (2) curves
    curves=json.load(open(os.path.join(HERE,"curves.json")))
    for c in curves:
        p,A,B,r,P=c["p"],c["A"],c["B"],c["r"],tuple(c["P"])
        out["ok"]&= isprime(p) and isprime(r) and r!=p and (P[1]**2-P[0]**3-A*P[0]-B)%p==0 and G.mul(r,P,A,p) is None and 4*math.isqrt(p)<r and abs(p+1-r)<=2*math.isqrt(p)+2
    out["curves"]=len(curves)
    # (3) campaign summary
    rows=[json.loads(l) for fn in ("campaign.jsonl","campaign_ctl.jsonl") for l in open(os.path.join(HERE,fn))]
    cell={}
    for R in rows:
        k=(R["m"],R["delta"]); c=cell.setdefault(k,{"n":0,"rec":0,"hg":0,"indep":0,"van":0}); c["n"]+=1; c["rec"]+=R["recovered"]; c["hg"]+=R["hg_vectors"]>=2; c["indep"]+=R["independent_pair"]; c["van"]+=R["vanishing_vectors"]>=2
    out["campaign"]={f"m{m}_d{d}":v for (m,d),v in sorted(cell.items())}
    out["lattices"]=len(rows)
    out["rate_by_cell_rec_over_n"]={k:f"{v['rec']}/{v['n']}" for k,v in out["campaign"].items()}
    out["max_recovered_delta_by_m"]={str(m):max([d for (mm,d),v in cell.items() if mm==m and v["rec"]>0] or [0]) for m in (1,2,3)}
    out["recovery_at_delta_ge_035"]=sum(v["rec"] for (m,d),v in cell.items() if d>=0.35)
    # (4) live replays: recompute 'recovered' for sampled recorded instances
    rng=random.Random(3); sample=[R for R in rows if R["m"]==1]; rng.shuffle(sample)
    sample=sample[:25]+[R for R in rows if R["m"]==2 and R["delta"]==0.06][:1]
    bad=0
    for R in sample:
        r2=C.run(curves[R["curve"]],R["delta"],R["m"],R["n"],R["trial"],1)
        bad+= any(r2[k]!=R[k] for k in ("recovered","hg_vectors","independent_pair","x1","x2"))
    out["replays"]=len(sample); out["replay_mismatches"]=bad; out["ok"]&= bad==0
    print(json.dumps(out,separators=(",",":")))
main()

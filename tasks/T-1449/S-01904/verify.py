#!/usr/bin/env python3
"""Stdlib verifier for T-1449: annealed DP density vs best fixed at equal memory cap B=512 stored DPs."""
import json, math, os, random
H = os.path.dirname(os.path.abspath(__file__)); B = 512; W = 64
def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,a,p):
    R=None
    while k:
        if k&1: R=add(R,P,a,p)
        P=add(P,P,a,p); k>>=1
    return R
curves = {b: json.load(open(os.path.join(H,"curves%d.json"%b))) for b in (36,40,44)}
ncert = 0
for b,cl in curves.items():
    for c in cl:
        p,a,bb,r,P = c["p"],c["a"],c["b"],c["r"],tuple(c["P"])
        assert isprime(p) and isprime(r) and p.bit_length()==b and (4*a**3+27*bb*bb)%p!=0
        assert (P[1]**2-P[0]**3-a*P[0]-bb)%p==0 and abs(p+1-r)**2<=4*p and r>4*math.isqrt(p)+2 and mul(r,P,a,p) is None
        ncert += 1
D = json.load(open(os.path.join(H,"data.json")))
cols = D["cols"]; rows = [dict(zip(cols,x)) for x in D["rows"]]
for x in rows:
    if x["found"]==0: x["found"]=x["n"]
    x["t_detect"]*=W; x["t_coll"]*=W
nver = 0
for x in rows:
    c = curves[x["bits"]][x["curve"]]; P = tuple(c["P"])
    assert x["ok"]==1 and x["found"]==x["n"] and mul(x["found"],P,c["a"],c["p"]) == mul(x["n"],P,c["a"],c["p"]) and 0 < x["n"] < c["r"]
    assert x["peak"] <= B and x["have_coll"]==1 and x["t_coll"] <= x["t_detect"] and x["t_detect"] % W == 0
    nver += 1
mean = lambda v: sum(v)/len(v)
def quant(v,q):
    s=sorted(v);i=q*(len(s)-1);lo=int(i);hi=min(lo+1,len(s)-1);return s[lo]+(s[hi]-s[lo])*(i-lo)
def boot(v,seed,B_=1000):
    rng=random.Random(seed);n=len(v);m=sorted(sum(v[int(rng.random()*n)] for _ in range(n))/n for _ in range(B_));return m[int(.025*B_)],m[int(.975*B_)]
def bootdiff(a,b,seed,B_=2000):
    rng=random.Random(seed);na,nb=len(a),len(b);m=sorted(sum(a[int(rng.random()*na)] for _ in range(na))/na-sum(b[int(rng.random()*nb)] for _ in range(nb))/nb for _ in range(B_));return m[int(.025*B_)],m[int(.975*B_)]
cells = {}
for x in rows: cells.setdefault((x["bits"],x["sched"]),[]).append(x)
S = {}
for (b,s),v in cells.items():
    sq = [math.sqrt(curves[b][x["curve"]]["r"]) for x in v]
    T = [x["t_detect"]/q for x,q in zip(v,sq)]; Wa = [(x["t_detect"]-x["t_coll"])/q for x,q in zip(v,sq)]
    S[(b,s)] = dict(n=len(v),T=T,Wa=Wa,mean=mean(T),ci=boot(T,b*100+len(s)+sum(map(ord,s))),q=[quant(T,z) for z in (.25,.5,.75,.9)],
                    wa=mean(Wa),peak=mean([x["peak"] for x in v]),peakmax=max(x["peak"] for x in v),ms=mean([x["mean_stored"] for x in v]),
                    fin=mean([x["stored"] for x in v]),drop=mean([1.0 if x["dropped"]>0 else 0.0 for x in v]),thin=mean([x["thinned"] for x in v]))
out = {"ok":True,"curves_certified":ncert,"solves_verified":nver,"cells":len(S),"min_solves_per_cell":min(s["n"] for s in S.values()),"cap_B":B,"peak_max":max(s["peakmax"] for s in S.values())}
for b in (36,40,44):
    fixed = [s for (bb,s) in S if bb==b and s.startswith("F")]
    bf = min(fixed,key=lambda s:S[(b,s)]["mean"]); out["b%d_best_fixed"%b]=bf; out["b%d_best_fixed_mean"%b]=round(S[(b,bf)]["mean"],3)
    for (bb,s),v in sorted(S.items()):
        if bb!=b: continue
        k="b%d_%s"%(b,s)
        out[k+"_mean"]=round(v["mean"],3); out[k+"_peak"]=round(v["peak"]); out[k+"_wasted"]=round(v["wa"],3)
        if s!=bf:
            lo,hi=bootdiff(v["T"],S[(b,bf)]["T"],b*7+sum(map(ord,s)))
            out[k+"_diff_vs_best_fixed_lo"]=round(lo,3); out[k+"_diff_vs_best_fixed_hi"]=round(hi,3)
            out[k+"_beats_best_fixed"]= 1 if hi<0 else 0
if os.environ.get("TABLE"):
    for b in (36,40,44):
        for (bb,s),v in sorted(S.items()):
            if bb==b: print(b,s,"n%d T/sqrt(r) mean %.3f [%.3f,%.3f] q25/50/75/90 %.2f/%.2f/%.2f/%.2f wasted %.3f peak %.0f (max %d) mean_stored %.0f final %.0f capped%% %.0f thin %.1f"%(v["n"],v["mean"],*v["ci"],*v["q"],v["wa"],v["peak"],v["peakmax"],v["ms"],v["fin"],100*v["drop"],v["thin"]))
print(json.dumps(out,sort_keys=True,separators=(",",":")))

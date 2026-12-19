"""Stdlib verifier for T-1817 (G3 = phi-only fold, G6 = phi+negation fold, canonical min-x, instant restart on any lag 2..12 cycle).
Certified j=0 curves (20 per size, 3 instances/curve at 28 bit... 10 at 28/32/36, 30 at 40), J=ceil(0.5 r^(1/4)), DP density 2^-DB with DB=round(log2(sqrt(r)/4)).
Closed form: p_fc(G3)=2/(9 J^2) per step (3-cycle needs u1=u2 in {w,w^2}, equal indices: 2/9 * 1/J^2); p_fc(G6)=1/(6J).
restarts/DP = p_fc/theta_eff;  gamma := (restarts/DP)*J/r^(1/4);  beta := 2^-DB / theta_eff (DP events per addition vs the density actually set)."""
import json,gzip,base64,random,math,os
D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"data.b64")).read())))
rnd=random.Random(11); out={}
def agg(d,idx):
    s=[sum(d["c"][i][k] for i in idx) for k in range(5)]; return s
def est(d,idx):
    n,ok,ad,dp,cy=agg(d,idx); J=d["J"]; DB=d["DB"]; r=sum(d["r"][i] for i in idx)/len(idx)
    th=dp/ad; return {"rd":cy/dp,"gamma":cy/dp*J/r**0.25,"beta":2.0**-DB/th,"kappa":th*r**0.5/4,"pfc_ratio":(cy/ad)/((2/(9*J*J)) if False else 1.0),"ops":ad/n/r**0.5}
def ci(d,key,pred=None):
    NC=len(d["c"]); base=est(d,range(NC))[key]
    bs=sorted(est(d,[rnd.randrange(NC) for _ in range(NC)])[key] for _ in range(1000)); return base,bs[25],bs[974]
slopes={}
for b in (28,32,36,40):
    for f in ("g3","g6"):
        d=D["%d_%s"%(b,f)]; NC=len(d["c"]); n,ok,ad,dp,cy=agg(d,range(NC)); J=d["J"]
        out["b%d_%s_solved"%(b,f)]="%d/%d"%(ok,n)
        for key in ("rd","gamma","beta","ops"):
            v,lo,hi=ci(d,key); out["b%d_%s_%s"%(b,f,key)]=round(v,4); out["b%d_%s_%s_lo"%(b,f,key)]=round(lo,4); out["b%d_%s_%s_hi"%(b,f,key)]=round(hi,4)
        pred=(2/(9*J*J)) if f=="g3" else 1/(6*J)
        out["b%d_%s_pfc_over_closed_form"%(b,f)]=round((cy/ad)/pred,3)
g=D["40_g3"]; v,lo,hi=ci(g,"gamma")
out["b40_g3_gamma_excludes_0.078"]=not(lo<=0.078<=hi); out["b40_g3_gamma_excludes_1/12"]=not(lo<=1/12<=hi)
# OLS slope of log(ops/sqrt r) vs log r for G3, bootstrap over curves within each size
def slope(vals):
    xs=[math.log(v[0]) for v in vals]; ys=[math.log(v[1]) for v in vals]; mx=sum(xs)/len(xs); my=sum(ys)/len(ys)
    return sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
def sl(idxs):
    vals=[]
    for b in (28,32,36,40):
        d=D["%d_g3"%b]; vals.append((sum(d["r"])/len(d["r"]),est(d,idxs[b])["ops"]))
    return slope(vals)
full={b:list(range(20)) for b in (28,32,36,40)}
bs=sorted(sl({b:[rnd.randrange(20) for _ in range(20)] for b in full}) for _ in range(1000))
out["g3_ols_slope"]=round(sl(full),4); out["g3_ols_slope_lo"]=round(bs[25],4); out["g3_ols_slope_hi"]=round(bs[974],4); out["g3_slope_contains_0"]=bs[25]<=0<=bs[974]
print(json.dumps(out,separators=(",",":")))

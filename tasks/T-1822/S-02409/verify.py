#!/usr/bin/env python3
"""Stdlib verifier for T-1822: trail policy at 48 bits (continuous C, restart-at-DP R1, restart-at-DP and on fruitless cycle R2).
Reads data.b64 (gzip JSON of 3600 per-solve rows), checks curve/instance sanity, recomputes paired ratio-of-sums with a cluster bootstrap
over the 8 curves (fixed xorshift stream) and the tests against sqrt(1+x) and 1. Prints one flat JSON line."""
import base64,gzip,json,math,os,sys
D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"data.b64")).read())))
CUR=D["curves"];ROWS=D["rows"];AN=["C","R1","R2"]
def isp(n):
    if n<2:return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0:return n==q
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in(1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def add(P,Q,p,a=0):
    if P is None:return Q
    if Q is None:return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0:return None
        l=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else:l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p;return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1:R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R
cur_ok=1
for c in CUR:
    p,b,r,P,be,la=c["p"],c["b"],c["r"],c["P"],c["beta"],c["lam"]
    ok=isp(p) and isp(r) and p%3==1 and r.bit_length()==48 and pow(be,3,p)==1 and be!=1 and (la*la+la+1)%r==0 and (P[1]**2-P[0]**3-b)%p==0
    ok=ok and mul(r,tuple(P),p) is None and mul(la,tuple(P),p)==(be*P[0]%p,P[1])
    cur_ok&=1 if ok else 0
n_ok=sum(1 for x in ROWS if x[5]==x[6] and 1<=x[5]<CUR[x[1]]["r"] and x[7]>0)
SP=12;B=2000
def cost(x,s):return x[7]+s*x[8]
cells=sorted({(x[3],x[4]) for x in ROWS},key=lambda t:(t[1],t[0]))
class Rng:
    def __init__(s,seed):s.s=seed
    def below(s,n):
        s.s^=(s.s<<13)&(2**64-1);s.s^=s.s>>7;s.s^=(s.s<<17)&(2**64-1);return s.s%n
def per_curve(rows,s):
    d=[0]*8
    for x in rows:d[x[1]]+=cost(x,s)
    return d
def boot(num,den,seed):
    g=Rng(seed);out=[]
    for _ in range(B):
        pk=[g.below(8) for _ in range(8)];out.append(sum(num[i] for i in pk)/sum(den[i] for i in pk))
    out.sort();return out[int(.025*B)],out[int(.975*B)]
out={"curves_ok":cur_ok,"n_solves":len(ROWS),"n_recovered_exact":n_ok,"n_cells":len(cells)}
cnt=0;res={}
for db,J in cells:
    x=2**db/(6*J);sq=math.sqrt(1+x)
    sel={a:[r for r in ROWS if r[0]==i and r[3]==db and r[4]==J] for i,a in enumerate(AN)}
    tag=f"{db}_{J}";out["n_"+tag]=min(len(v) for v in sel.values());out["x_"+tag]=round(x,3);out["sq_"+tag]=round(sq,4)
    for a in ("R1","R2"):
        num=per_curve(sel[a],SP);den=per_curve(sel["C"],SP);rt=sum(num)/sum(den);lo,hi=boot(num,den,12345+cnt);cnt+=1
        out[f"{a}_{tag}"]=round(rt,4);out[f"{a}_{tag}_lo"]=round(lo,4);out[f"{a}_{tag}_hi"]=round(hi,4)
        out[f"{a}_{tag}_in_sq"]=int(lo<=sq<=hi);out[f"{a}_{tag}_in_1"]=int(lo<=1<=hi)
        for s in (0,48):out[f"{a}_{tag}_s{s}"]=round(sum(per_curve(sel[a],s))/sum(per_curve(sel["C"],s)),4)
    for a in AN:
        rr=sel[a];m=len(rr)
        out[f"dpent_{a}_{tag}"]=round(sum(r[9]-r[11] for r in rr)/m,1);out[f"restarts_{a}_{tag}"]=round(sum(r[8] for r in rr)/m,1)
        out[f"dpend_{a}_{tag}"]=round(sum(r[10] for r in rr)/m,1);out[f"cap_{a}_{tag}"]=sum(r[12] for r in rr)
        out[f"merges_{a}_{tag}"]=round(sum(r[11] for r in rr)/m,2);out[f"adds_{a}_{tag}"]=round(sum(r[7] for r in rr)/m)
out["R1_in_sq_cells"]=sum(out[f"R1_{db}_{J}_in_sq"] for db,J in cells);out["R1_in_1_cells"]=sum(out[f"R1_{db}_{J}_in_1"] for db,J in cells)
out["R2_in_sq_cells"]=sum(out[f"R2_{db}_{J}_in_sq"] for db,J in cells);out["R2_in_1_cells"]=sum(out[f"R2_{db}_{J}_in_1"] for db,J in cells)
g=Rng(777);pc={(a,db,J):(per_curve([r for r in ROWS if r[0]==ai and r[3]==db and r[4]==J],SP)) for ai,a in enumerate(AN) for db,J in cells}
pl={"R1":[],"R2":[]}
for _ in range(B):
    pk=[g.below(8) for _ in range(8)]
    for a in ("R1","R2"):
        v=0
        for db,J in cells:
            sqx=math.sqrt(1+2**db/(6*J));v+=(sum(pc[(a,db,J)][i] for i in pk)/sum(pc[("C",db,J)][i] for i in pk))/(sqx if a=="R2" else 1)
        pl[a].append(v/len(cells))
for a in pl:
    z=sorted(pl[a]);pt=0
    for db,J in cells:
        sqx=math.sqrt(1+2**db/(6*J));pt+=(sum(pc[(a,db,J)])/sum(pc[("C",db,J)]))/(sqx if a=="R2" else 1)
    out[a+("_pool_vs_1" if a=="R1" else "_pool_vs_sq")]=round(pt/len(cells),4);out[a+"_pool_lo"]=round(z[int(.025*B)],4);out[a+"_pool_hi"]=round(z[int(.975*B)],4)
print(json.dumps(out,separators=(",",":")))

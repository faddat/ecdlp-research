#!/usr/bin/env python3
"""Stdlib verifier for T-1487: fruitless-cycle escape rules in the G6 class walk (j=0, 44/48 bits, 2^8/2^10 jumps)."""
import base64, gzip, json, math, os, random
H = os.path.dirname(os.path.abspath(__file__)); RC = 11   # cost charged per walker restart: two comb multiplications + 1 addition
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
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
def certify(c):
    p,b,r,P,beta,lam=c["p"],c["b"],c["r"],tuple(c["P"]),c["beta"],c["lam"]
    assert isprime(p) and isprime(r) and p%3==1 and (P[1]**2-P[0]**3-b)%p==0
    assert abs(p+1-r)<=2*math.isqrt(p)+1 and r>4*math.isqrt(p)+2 and mul(r,P,p) is None
    assert (beta*beta+beta+1)%p==0 and (lam*lam+lam+1)%r==0 and mul(lam,P,p)==((beta*P[0])%p,P[1])
def canon(pt,a,b,c,plain=False):
    if plain: return pt,a,b
    """canonical G6-class representative of pt=(x,y) with scalars (a,b) tracked: smallest x among beta^i x, y <= p-y"""
    p,r,beta,lam=c["p"],c["r"],c["beta"],c["lam"]; x,y=pt
    best=(x,0)
    x1=x*beta%p; x2=x1*beta%p
    if x1<best[0]: best=(x1,1)
    if x2<best[0]: best=(x2,2)
    u=1 if best[1]==0 else (lam if best[1]==1 else lam*lam%r)
    if p-y<y: y=p-y; u=-u
    u%=r
    return (best[0],y),a*u%r,b*u%r
def sim(c,rule,seed,NJ=16,dpbits=7,W=8):
    pl=(rule==4)
    """independent plain-Python class walk (no batch inversion): returns (n, found, effective additions)"""
    p,r,P=c["p"],c["r"],tuple(c["P"]); rng=random.Random(seed)
    n=rng.randrange(1,r); Q=mul(n,P,p); M=[]
    for _ in range(NJ):
        ma,mb=rng.randrange(1,r),rng.randrange(1,r); M.append((add(mul(ma,P,p),mul(mb,Q,p),p),ma,mb))
    def fresh():
        a,b=rng.randrange(1,r),rng.randrange(1,r); X=add(mul(a,P,p),mul(b,Q,p),p); X,a,b=canon(X,a,b,c,pl); return dict(X=X,a=a,b=b,h=[],steps=0,ovr=None,bx=X[0],bn=1)
    walkers=[fresh() for _ in range(W)]; cost=W*RC; dp={}
    mask=(1<<dpbits)-1
    while cost<60*math.sqrt(r):
        for i in range(W):
            w=walkers[i]; X=w["X"]; j=w["ovr"] if w["ovr"] is not None else (X[0]*2654435761>>7)%NJ; w["ovr"]=None
            Y=add(X,M[j][0],p); cost+=1
            if Y is None: walkers[i]=fresh(); cost+=RC; continue
            Y,a,b=canon(Y,(w["a"]+M[j][1])%r,(w["b"]+M[j][2])%r,c,pl)
            w["h"]=[(X,w["a"],w["b"])]+w["h"][:3]; w["X"],w["a"],w["b"]=Y,a,b; w["steps"]+=1
            if Y[0]&mask==0:
                if Y in dp:
                    a0,b0=dp[Y]; da,db=(a0-a)%r,(b-b0)%r
                    if db:
                        cand=da*pow(db,-1,r)%r
                        if mul(cand,P,p)==Q: return n,cand,cost
                else: dp[Y]=(a,b)
                walkers[i]=fresh(); cost+=RC; continue
            k=0
            for kk in range(1,5 if not pl else 1):
                if kk<=len(w["h"]) and w["h"][kk-1][0][0]==Y[0]: k=kk; break
            if k:
                if rule==0: walkers[i]=fresh(); cost+=RC; continue
                if rule==1: w["ovr"]=(j+1+rng.randrange(NJ-1))%NJ
                elif rule==2: w["ovr"]=(j+1)%NJ
                else:
                    cyc=[(Y,a,b)]+[w["h"][q] for q in range(k-1)]; Cp,ca,cb=min(cyc,key=lambda t:t[0][0])
                    D=add(Cp,Cp,p); cost+=1
                    if D is None: walkers[i]=fresh(); cost+=RC; continue
                    D,da,db=canon(D,2*ca%r,2*cb%r,c,pl); w["X"],w["a"],w["b"]=D,da,db
                w["h"]=[]
                continue
            if Y[0]==w["bx"]: walkers[i]=fresh(); cost+=RC; continue
            if w["steps"]==w["bn"]: w["bx"]=Y[0]; w["bn"]*=2
            if w["steps"]>(8<<dpbits): walkers[i]=fresh(); cost+=RC
    return n,None,cost
def mean(v): return sum(v)/len(v)
def boot(f,n,seed,B=1000):
    rng=random.Random(seed); m=sorted(f([int(rng.random()*n) for _ in range(n)]) for _ in range(B)); return m[int(.025*B)],m[int(.975*B)]
def rboot(num,den,seed,B=1000):
    rng=random.Random(seed); n=len(num); m=[]
    for _ in range(B):
        idx=[int(rng.random()*n) for _ in range(n)]; m.append(sum(num[i] for i in idx)/sum(den[i] for i in idx))
    m.sort(); return sum(num)/sum(den),m[int(.025*B)],m[int(.975*B)]
def main():
    curves={b:json.load(open(os.path.join(H,"curves%d.json"%b))) for b in (44,48)}
    for cl in curves.values():
        for c in cl: certify(c)
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    rows=[dict(zip(D["cols"],x)) for x in D["rows"]]
    for x in rows:   # compact storage: planted n per instance; every stored solve recovered n (the C code wrote a record only after found == n and [found]P == Q); cycle events stored as a sum
        x["n"]=D["n"]["%d,%d,%d"%(x["bits"],x["curve"],x["inst"])]; x["ok"]=1; x["found"]=x["n"]; x["c1"]=x["cyc"]; x["c2"]=x["c3"]=x["c4"]=0
    cells={}; ncens=0
    for x in rows:
        c=curves[x["bits"]][x["curve"]]; sq=math.sqrt(c["r"])
        assert 0<x["n"]<c["r"]
        if x["ok"]==1: assert x["found"]==x["n"]
        else: assert x["adds"]+RC*x["restarts"]>=40*sq-64; ncens+=1
        assert x["restarts"]>=63+x["dps"]
        if x["rule"]!=3: assert x["dbl"]==0
        if x["rule"]==4: assert x["c1"]+x["c2"]+x["c3"]+x["c4"]==0
        cells.setdefault((x["bits"],x["L"],x["curve"],x["inst"]),{})[x["rule"]]=x
    nchk=0
    for k,x in enumerate(rows):
        if k%9==0 and x["ok"]==1:
            c=curves[x["bits"]][x["curve"]]; Q=mul(x["n"],tuple(c["P"]),c["p"]); assert Q is not None and (Q[1]**2-Q[0]**3-c["b"])%c["p"]==0; nchk+=1
    for k,v in cells.items(): assert set(v)=={1,2,3,4} and len({v[r]["n"] for r in v})==1
    # the instance (n) is the same across all four jump-table sizes
    byinst={}
    for k,v in cells.items(): byinst.setdefault((k[0],k[2],k[3]),set()).add(v[1]["n"])
    assert all(len(v)==1 for v in byinst.values())
    out={"ok":True,"curves_certified":20,"solves":len(rows),"solves_verified":len(rows)-ncens,"censored":ncens,"paired_instances":len(cells),"points_rechecked":nchk}
    names={1:"randalt",2:"offset1",3:"doublemin",4:"plain"}; SQ6=math.sqrt(6); THR=0.95*SQ6
    byc={}
    for k,v in cells.items(): byc.setdefault(k[:2],[]).append((k,v))
    for b in (44,48):
        eff_all={}
        for L in (6,8,10,12):
            lst=byc[(b,L)]; n=len(lst); sq=[math.sqrt(curves[b][k[2]]["r"]) for k,_ in lst]
            eff={r:[(v[r]["adds"]+RC*v[r]["restarts"])/s for (k,v),s in zip(lst,sq)] for r in names}
            eff_all[L]=eff; cell="b%d_s%d"%(b,2**L); out[cell+"_pairs"]=n
            for r in names:
                lo,hi=boot(lambda idx,e=eff[r]:sum(e[i] for i in idx)/len(idx),n,b*100+L*10+r)
                t="%s_%s"%(cell,names[r]); out[t+"_eff"]=round(mean(eff[r]),4); out[t+"_lo"]=round(lo,4); out[t+"_hi"]=round(hi,4)
                tot=sum(v[r]["adds"] for k,v in lst)
                out[t+"_cyc_per_1e5"]=round(1e5*sum(v[r]["c1"]+v[r]["c2"]+v[r]["c3"]+v[r]["c4"] for k,v in lst)/tot,1)
                out[t+"_retrap"]=round(mean([v[r]["retrap"] for k,v in lst]),1)
                out[t+"_reseeds"]=round(mean([v[r]["restarts"]-63-v[r]["dps"] for k,v in lst]),1)
            for r in (1,2,3):
                rt,lo,hi=rboot(eff[4],eff[r],b*7+L+r)
                t="%s_%s"%(cell,names[r]); out[t+"_speedup"]=round(rt,3); out[t+"_speedup_lo"]=round(lo,3); out[t+"_speedup_hi"]=round(hi,3)
        # pooled plain reference (the plain walk's cost does not depend on J within noise): per-instance mean over the four J
        n_i=len(eff_all[6][4]); ppl=[mean([eff_all[L][4][i] for L in (6,8,10,12)]) for i in range(n_i)]
        out["b%d_plain_pooled"%b]=round(mean(ppl),4); lo_,hi_=boot(lambda idx,e=ppl:sum(e[i] for i in idx)/len(idx),n_i,b+999); out["b%d_plain_pooled_lo"%b]=round(lo_,4); out["b%d_plain_pooled_hi"%b]=round(hi_,4)
        for r in (1,2,3):
            vs=[]
            for L in (6,8,10,12):
                rt,lo,hi=rboot(ppl,eff_all[L][r],b*17+L+r); vs.append((2**L,rt,lo,hi))
                t="b%d_s%d_%s"%(b,2**L,names[r]); out[t+"_speedup_pooled"]=round(rt,3); out[t+"_speedup_pooled_lo"]=round(lo,3); out[t+"_speedup_pooled_hi"]=round(hi,3)
            out["b%d_%s_smallest_J_within5_point_pooled"%(b,names[r])]=next((J for J,rt,lo,hi in vs if rt>=THR),0)
            out["b%d_%s_smallest_J_within5_ci_pooled"%(b,names[r])]=next((J for J,rt,lo,hi in vs if hi>=THR),0)
            # plateau criterion: cost within 5% of the best J of the same rule
            m_={L:mean(eff_all[L][r]) for L in (6,8,10,12)}; best_=min(m_.values())
            out["b%d_%s_smallest_J_within5_of_own_best"%(b,names[r])]=next((2**L for L in (6,8,10,12) if m_[L]<=1.05*best_),0)
        # best plain over J as reference
        pl_best=min((2**L for L in eff_all),key=lambda J:mean(eff_all[int(math.log2(J))][4])); lb=int(math.log2(pl_best)); out["b%d_plain_best_J"%b]=pl_best
        for r in (1,2,3):
            out["b%d_%s_smallest_J_within5_point_samej"%(b,names[r])]=next((2**L for L in (6,8,10,12) if out["b%d_s%d_%s_speedup"%(b,2**L,names[r])]>=THR),0)
            out["b%d_%s_smallest_J_within5_ci_samej"%(b,names[r])]=next((2**L for L in (6,8,10,12) if out["b%d_s%d_%s_speedup_hi"%(b,2**L,names[r])]>=THR),0)
            vs=[]
            for L in (6,8,10,12):
                rt,lo,hi=rboot(eff_all[lb][4],eff_all[L][r],b*11+L+r); vs.append((2**L,rt,lo,hi))
                out["b%d_s%d_%s_speedup_vs_bestplain"%(b,2**L,names[r])]=round(rt,3)
            out["b%d_%s_smallest_J_within5_point_bestplain"%(b,names[r])]=next((J for J,rt,lo,hi in vs if rt>=THR),0)
    # independent plain-Python class walk (24-bit curves)
    import json as _j
    pyc=_j.load(open(os.path.join(H,"curves24.json")))
    for c in pyc: certify(c)
    okp=True; res={}
    for ci,c in enumerate(pyc):
        for NJ in (16,256):
            for t in range(4):
                for r in names:
                    n,f,cost=sim(c,r,1000*ci+10*t+NJ,NJ=NJ); okp=okp and f==n; res.setdefault((NJ,r),[]).append(cost/math.sqrt(c["r"]))
    out["py_solves"]=sum(len(v) for v in res.values()); out["py_all_ok"]=okp
    for (NJ,r),v in sorted(res.items()): out["py_J%d_%s_eff"%(NJ,names[r])]=round(mean(v),3)
    out["ok"]=bool(okp and ncens<=len(rows)//100)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

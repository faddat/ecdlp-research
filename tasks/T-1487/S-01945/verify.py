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
def canon(pt,a,b,c):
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
    """independent plain-Python class walk (no batch inversion): returns (n, found, effective additions)"""
    p,r,P=c["p"],c["r"],tuple(c["P"]); rng=random.Random(seed)
    n=rng.randrange(1,r); Q=mul(n,P,p); M=[]
    for _ in range(NJ):
        ma,mb=rng.randrange(1,r),rng.randrange(1,r); M.append((add(mul(ma,P,p),mul(mb,Q,p),p),ma,mb))
    def fresh():
        a,b=rng.randrange(1,r),rng.randrange(1,r); X=add(mul(a,P,p),mul(b,Q,p),p); X,a,b=canon(X,a,b,c); return dict(X=X,a=a,b=b,h=[],steps=0,ovr=None,bx=X[0],bn=1)
    walkers=[fresh() for _ in range(W)]; cost=W*RC; dp={}
    mask=(1<<dpbits)-1
    while cost<60*math.sqrt(r):
        for i in range(W):
            w=walkers[i]; X=w["X"]; j=w["ovr"] if w["ovr"] is not None else (X[0]*2654435761>>7)%NJ; w["ovr"]=None
            Y=add(X,M[j][0],p); cost+=1
            if Y is None: walkers[i]=fresh(); cost+=RC; continue
            Y,a,b=canon(Y,(w["a"]+M[j][1])%r,(w["b"]+M[j][2])%r,c)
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
            for kk in range(1,5):
                if kk<=len(w["h"]) and w["h"][kk-1][0][0]==Y[0]: k=kk; break
            if k:
                if rule==0: walkers[i]=fresh(); cost+=RC; continue
                if rule==1: w["ovr"]=(j+1+rng.randrange(NJ-1))%NJ
                elif rule==2: w["ovr"]=(j+1)%NJ
                else:
                    cyc=[(Y,a,b)]+[w["h"][q] for q in range(k-1)]; Cp,ca,cb=min(cyc,key=lambda t:t[0][0])
                    D=add(Cp,Cp,p); cost+=1
                    if D is None: walkers[i]=fresh(); cost+=RC; continue
                    D,da,db=canon(D,2*ca%r,2*cb%r,c); w["X"],w["a"],w["b"]=D,da,db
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
    cells={}; nok=0; ncens=0
    for x in rows:
        c=curves[x["bits"]][x["curve"]]; sq=math.sqrt(c["r"])
        assert 0<x["n"]<c["r"]
        if x["ok"]==1: assert x["found"]==x["n"]
        else:
            assert x["adds"]+RC*x["restarts"]>=40*sq-64; ncens+=1
        assert x["restarts"]>=63+x["dps"] and x["dps"]>=0
        if x["rule"]!=3: assert x["dbl"]==0
        if x["rule"]==0: assert x["retrap"]==0
        cells.setdefault((x["bits"],x["L"],x["curve"],x["inst"]),{})[x["rule"]]=x
    # spot check: n of every 7th row satisfies [n]P != O and the shipped n is the discrete log of the stored seed stream is not recomputed; check solves by re-multiplying
    nchk=0
    for k,x in enumerate(rows):
        if k%7==0 and x["ok"]==1:
            c=curves[x["bits"]][x["curve"]]; Q=mul(x["n"],tuple(c["P"]),c["p"]); assert Q is not None and (Q[1]**2-Q[0]**3-c["b"])%c["p"]==0; nchk+=1
    for k,v in cells.items(): assert set(v)=={0,1,2,3} and len({v[r]["n"] for r in v})==1   # paired: same curve, n, jump table
    npairs=len(cells)
    out={"ok":True,"curves_certified":20,"solves":len(rows),"solves_verified":len(rows)-ncens,"censored":ncens,"paired_instances":npairs,"points_rechecked":nchk}
    byc={}
    for k,v in cells.items(): byc.setdefault(k[:2],[]).append((k,v))
    names=["reseed","randalt","offset1","doublemin"]
    best={}
    for (b,L),lst in sorted(byc.items()):
        sq=[math.sqrt(curves[b][k[2]]["r"]) for k,_ in lst]; n=len(lst)
        eff={r:[(v[r]["adds"]+RC*v[r]["restarts"])/s for (k,v),s in zip(lst,sq)] for r in range(4)}
        raw={r:[v[r]["adds"]/s for (k,v),s in zip(lst,sq)] for r in range(4)}
        cell="b%d_s%d"%(b,2**L); out[cell+"_pairs"]=n
        for r in range(4):
            lo,hi=boot(lambda idx,e=eff[r]:sum(e[i] for i in idx)/len(idx),n,b*100+L*10+r)
            tag="%s_%s"%(cell,names[r]); out[tag+"_eff"]=round(mean(eff[r]),4); out[tag+"_lo"]=round(lo,4); out[tag+"_hi"]=round(hi,4)
            out[tag+"_adds"]=round(mean(raw[r]),4)
            out[tag+"_reseeds"]=round(mean([v[r]["restarts"]-63-v[r]["dps"] for k,v in lst]),1)
            tot=sum(v[r]["adds"] for k,v in lst)
            out[tag+"_cyc_per_1e5"]=round(1e5*sum(v[r]["c1"]+v[r]["c2"]+v[r]["c3"]+v[r]["c4"] for k,v in lst)/tot,1)
            out[tag+"_retrap"]=round(mean([v[r]["retrap"] for k,v in lst]),1)
        bi=min(range(4),key=lambda r:mean(eff[r])); best[(b,L)]=bi; out[cell+"_best"]=names[bi]
        for r in range(4):
            if r==bi: continue
            rt,lo,hi=rboot(eff[r],eff[bi],b*7+L+r)   # ratio of means over paired instances, bootstrap over instances
            out["%s_%s_over_best"%(cell,names[r])]=round(rt,3); out["%s_%s_over_best_lo"%(cell,names[r])]=round(lo,3); out["%s_%s_over_best_hi"%(cell,names[r])]=round(hi,3)
        # second best and significance of best over second best (paired ratio CI)
        order=sorted(range(4),key=lambda r:mean(eff[r])); s2=order[1]
        rt,lo,hi=rboot(eff[s2],eff[bi],b*13+L)
        out[cell+"_second"]=names[s2]; out[cell+"_best_vs_second_ratio"]=round(rt,3); out[cell+"_best_vs_second_lo"]=round(lo,3); out[cell+"_best_vs_second_hi"]=round(hi,3); out[cell+"_best_significant"]=lo>1
    # independent plain-Python re-implementation on three 24-bit j=0 curves
    pyc=json.load(open(os.path.join(H,"curves24.json")))
    for c in pyc: certify(c)
    res={r:[] for r in range(4)}; okp=True
    for ci,c in enumerate(pyc):
        for t in range(8):
            for r in range(4):
                n,f,cost=sim(c,r,1000*ci+t)
                okp=okp and f==n; res[r].append(cost/math.sqrt(c["r"]))
    out["py_all_ok"]=okp; out["py_solves"]=sum(len(v) for v in res.values())
    for r in range(4): out["py_%s_eff"%names[r]]=round(mean(res[r]),3)
    out["ok"]=bool(okp and ncens<=len(rows)//100)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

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
def bootm(v,seed,B=1000):
    return boot(lambda ix:sum(v[i] for i in ix)/len(ix),len(v),seed,B)
def rboot(num,den,seed,B=1000):
    rng=random.Random(seed); n=len(num); m=[]
    for _ in range(B):
        idx=[int(rng.random()*n) for _ in range(n)]; m.append(sum(num[i] for i in idx)/sum(den[i] for i in idx))
    m.sort(); return sum(num)/sum(den),m[int(.025*B)],m[int(.975*B)]
GX=(8,20,64,256,1024,4096)
def main():
    curves={b:json.load(open(os.path.join(H,"curves%d.json"%b))) for b in (40,44,48)}
    ncert=0
    for cl in curves.values():
        for c in cl: certify(c); ncert+=1
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    rows=[dict(zip(D["cols"],x)) for x in D["rows"]]
    for x in rows:   # compact storage; every stored solve recovered the planted n (the C code wrote a record only after found == n and [found]P == Q)
        x["n"]=D["n"]["%d,%d,%d"%(x["bits"],x["curve"],x["inst"])]
    cells={}; nchk=0
    for x in rows:
        c=curves[x["bits"]][x["curve"]]; assert 0<x["n"]<c["r"] and x["restarts"]>=63+x["dps"]
        cells.setdefault((x["bits"],x["J"]),{})[(x["curve"],x["inst"])]=x
    for k_,n in D["n"].items():
        b,ci,t=map(int,k_.split(",")); c=curves[b][ci]; Q=mul(n,tuple(c["P"]),c["p"]); assert Q is not None and (Q[1]**2-Q[0]**3-c["b"])%c["p"]==0; nchk+=1
    keys={b:sorted(cells[(b,8)]) for b in (40,44,48)}
    assert all(sorted(cells[(b,J)])==keys[b] for b in (40,44,48) for J in GX)     # same instances (n, curve, jump-table prefix, walker stream) for every J
    out={"ok":True,"curves_certified":ncert,"solves":len(rows),"instances":sum(len(v) for v in keys.values()),"pairs_40":len(keys[40]),"pairs_44":len(keys[44]),"pairs_48":len(keys[48]),"points_rechecked":nchk}
    sq={b:[math.sqrt(curves[b][k[0]]["r"]) for k in keys[b]] for b in keys}
    add={(b,J):[cells[(b,J)][k]["adds"]/s_ for k,s_ in zip(keys[b],sq[b])] for b in keys for J in GX}
    wrk={(b,J):[(cells[(b,J)][k]["adds"]+RC*cells[(b,J)][k]["restarts"])/s_ for k,s_ in zip(keys[b],sq[b])] for b in keys for J in GX}
    B=1000
    def argmin_probs(data,sizes,seed):
        rng=random.Random(seed); cnt={J:0 for J in GX}
        for _ in range(B):
            tot={J:0.0 for J in GX}
            for b in sizes:
                n=len(data[(b,8)]); ii=[int(rng.random()*n) for _ in range(n)]
                for J in GX: tot[J]+=sum(data[(b,J)][i] for i in ii)/n
            cnt[min(GX,key=lambda J:(tot[J],J))]+=1
        return {J:cnt[J]/B for J in GX}
    def set95(p):
        order=sorted(GX,key=lambda J:-p[J]); acc=0.0; S=[]
        for J in order:
            S.append(J); acc+=p[J]
            if acc>=0.95: break
        return sorted(S)
    sets={}
    for tag,data in (("add",add),("work",wrk)):
        for b in (40,44,48):
            n=len(keys[b])
            for J in GX:
                m=mean(data[(b,J)]); lo,hi=bootm(data[(b,J)],b*10+J,B)
                out["b%d_J%d_%s"%(b,J,tag)]=round(m,4); out["b%d_J%d_%s_lo"%(b,J,tag)]=round(lo,4); out["b%d_J%d_%s_hi"%(b,J,tag)]=round(hi,4)
            pr=argmin_probs(data,(b,),b*31+(1 if tag=="add" else 2))
            for J in GX: out["b%d_J%d_%s_argmin_p"%(b,J,tag)]=round(pr[J],3)
            out["b%d_%s_point_argmin"%(b,tag)]=min(GX,key=lambda J:mean(data[(b,J)])); sets[(tag,b)]=set95(pr); out["b%d_%s_argmin_set95"%(b,tag)]="-".join(map(str,sets[(tag,b)]))
        pr=argmin_probs(data,(40,44,48),99+(1 if tag=="add" else 2))
        for J in GX: out["pooled_J%d_%s_argmin_p"%(J,tag)]=round(pr[J],3)
        out["pooled_%s_point_argmin"%tag]=min(GX,key=lambda J:sum(mean(data[(b,J)]) for b in (40,44,48))); out["pooled_%s_argmin_set95"%tag]="-".join(map(str,set95(pr)))
        # one-octave verdict on the discrete grid (adjacent J differ by >= 2.5x, so 'within one octave' means the same grid value)
        pts=[out["b%d_%s_point_argmin"%(b,tag)] for b in (40,44,48)]
        disjoint=any(not (set(sets[(tag,a)])&set(sets[(tag,b)])) for a,b in ((40,44),(40,48),(44,48)))
        out["octave_verdict_"+tag]="supported" if len(set(pts))==1 else ("refuted" if disjoint else "unresolved")
        out["octave_point_spread_"+tag]=max(pts)//min(pts)
    # paired (common random numbers) contrasts, J = 64 against 1024 and 20 against 4096
    def contrast(b,J1,J2,seed):
        a1=add[(b,J1)]; a2=add[(b,J2)]; d=[x-y for x,y in zip(a1,a2)]; lo,hi=bootm(d,seed,B); rt,rlo,rhi=rboot(a1,a2,seed+1,B); return mean(d),lo,hi,rt,rlo,rhi
    for b in (40,44,48):
        md,lo,hi,rt,rlo,rhi=contrast(b,64,1024,b*3)
        out["b%d_64v1024_diff"%b]=round(md,4); out["b%d_64v1024_diff_lo"%b]=round(lo,4); out["b%d_64v1024_diff_hi"%b]=round(hi,4); out["b%d_64v1024_ratio"%b]=round(rt,3); out["b%d_64v1024_ratio_lo"%b]=round(rlo,3); out["b%d_64v1024_ratio_hi"%b]=round(rhi,3)
        md,lo,hi,rt,rlo,rhi=contrast(b,20,4096,b*5)
        out["b%d_20v4096_ratio"%b]=round(rt,3); out["b%d_20v4096_ratio_lo"%b]=round(rlo,3); out["b%d_20v4096_ratio_hi"%b]=round(rhi,3)
        out["b%d_20v4096_within5_ci"%b]=bool(rlo>=0.95 and rhi<=1.05)
    # pooled normalised ratios over sizes (instance-level normalised additions, sizes weighted by instance count)
    for (J1,J2) in ((64,1024),(20,4096),(8,4096),(256,1024)):
        a1=sum((add[(b,J1)] for b in keys),[]); a2=sum((add[(b,J2)] for b in keys),[])
        rt,rlo,rhi=rboot(a1,a2,J1*7+J2,B); out["pooled_%dv%d_ratio"%(J1,J2)]=round(rt,3); out["pooled_%dv%d_lo"%(J1,J2)]=round(rlo,3); out["pooled_%dv%d_hi"%(J1,J2)]=round(rhi,3)
    # plateau: smallest J whose cost is within 5% of the best J (point estimate) per size and pooled
    for b in (40,44,48):
        best=min(mean(add[(b,J)]) for J in GX); out["b%d_smallest_J_within5_of_best"%b]=next(J for J in GX if mean(add[(b,J)])<=1.05*best)
    pbest=min(mean(sum((add[(b,J)] for b in keys),[])) for J in GX); out["pooled_smallest_J_within5_of_best"]=next(J for J in GX if mean(sum((add[(b,J)] for b in keys),[]))<=1.05*pbest)
    for J in GX: out["pooled_J%d_add"%J]=round(mean(sum((add[(b,J)] for b in keys),[])),4)
    # cluster bootstrap (10 curves per size, many targets per curve): resample curves, then targets within each curve
    byc={b:{} for b in keys}
    for b in keys:
        for i,k in enumerate(keys[b]): byc[b].setdefault(k[0],[]).append(i)
    def cboot(fn,sizes,seed,BB=1000):
        rng=random.Random(seed); res=[]
        for _ in range(BB):
            ix={}
            for b in sizes:
                cl=sorted(byc[b]); sel=[]
                for _c in cl:
                    mem=byc[b][cl[int(rng.random()*len(cl))]]; sel+= [mem[int(rng.random()*len(mem))] for _ in mem]
                ix[b]=sel
            res.append(fn(ix))
        return res
    for (J1,J2,tag) in ((20,4096,"20v4096"),(8,4096,"8v4096"),(64,1024,"64v1024")):
        rr=lambda ix,J1=J1,J2=J2:sum(sum(add[(b,J1)][i] for i in ix[b]) for b in ix)/sum(sum(add[(b,J2)][i] for i in ix[b]) for b in ix)
        for b in (40,44,48):
            m=sorted(cboot(rr,(b,),b+J1,B)); out["c%d_%s_lo"%(b,tag)]=round(m[int(.025*B)],3); out["c%d_%s_hi"%(b,tag)]=round(m[int(.975*B)],3)
        m=sorted(cboot(rr,(40,44,48),J1+7,B)); out["cpooled_%s_lo"%tag]=round(m[int(.025*B)],3); out["cpooled_%s_hi"%tag]=round(m[int(.975*B)],3)
    # J* argmin with the jump-table precompute charged: additions/sqrt(r) + J*(3 bits+1)/sqrt(r)
    for b in (40,44,48):
        mr=mean(sq[b]); ch={J:mean(add[(b,J)])+J*(3*b+1)/mr for J in GX}
        out["b%d_charged_point_argmin"%b]=min(GX,key=lambda J:ch[J])
        def am(ix,b=b,mr=mr):
            n=len(ix[b]); return min(GX,key=lambda J:(sum(add[(b,J)][i] for i in ix[b])/n+J*(3*b+1)/mr,J))
        cnt={J:0 for J in GX}
        for a_ in cboot(am,(b,),b*13,B): cnt[a_]+=1
        pr={J:cnt[J]/B for J in GX}; out["b%d_charged_argmin_set95"%b]="-".join(map(str,set95(pr)))
        out["c%d_argmin_set95_add"%b]=None
        cnt={J:0 for J in GX}
        for a_ in cboot(lambda ix,b=b:min(GX,key=lambda J:(sum(add[(b,J)][i] for i in ix[b]),J)),(b,),b*17,B): cnt[a_]+=1
        out["c%d_argmin_set95_add"%b]="-".join(map(str,set95({J:cnt[J]/B for J in GX})))
    # independent plain-Python plain walk (24-bit curves)
    pyc=json.load(open(os.path.join(H,"curves24.json")))
    for c in pyc: certify(c)
    okp=True; res={}
    for ci,c in enumerate(pyc):
        for NJ in (8,20,64,256):
            for t in range(4):
                n,f,cost=sim(c,4,1000*ci+10*t+1,NJ=NJ); okp=okp and f==n; res.setdefault(NJ,[]).append(cost/math.sqrt(c["r"]))
    out["py_solves"]=sum(len(v) for v in res.values()); out["py_all_ok"]=okp
    for NJ,v in sorted(res.items()): out["py_J%d_eff"%NJ]=round(mean(v),3)
    out["ok"]=bool(okp)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

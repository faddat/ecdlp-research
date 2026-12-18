#!/usr/bin/env python3
"""Stdlib verifier for T-1587: cycle escape rules of the negation-map DP rho (index+1, dedicated escape jump, hash reseed), J=256, 44 and 48 bits."""
import base64, gzip, json, math, os, random, zlib
H = os.path.dirname(os.path.abspath(__file__)); M64 = (1<<64)-1; RC = 11; SIZES = (44,48); RULES = (2,5,6); CAPX = 8.0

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
def planted_n(r,seed,t):
    s=(seed*0xD1B54A32D192ED03 ^ ((t+1)*0x9E3779B97F4A7C15&M64))&M64
    s=(s+0x9E3779B97F4A7C15)&M64; z=s; z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M64; z=((z^(z>>27))*0x94D049BB133111EB)&M64; z^=z>>31
    return 1+z%(r-1)
def mean(v): return sum(v)/len(v)
def cluster_ratio(num,den,groups,seed,B=1000):
    gl=sorted(groups); rng=random.Random(seed); out=[]
    for _ in range(B):
        sn=sd=0.0
        for _g in gl:
            m=groups[gl[int(rng.random()*len(gl))]]
            for _i in m:
                i=m[int(rng.random()*len(m))]; sn+=num[i]; sd+=den[i]
        out.append(sn/sd)
    out.sort(); return sum(num)/sum(den),out[int(.025*B)],out[int(.975*B)]
def canon_neg(pt,a,b,r,p):
    x,y=pt
    if p-y<y: return (x,p-y),(r-a)%r,(r-b)%r
    return pt,a,b
def mix(z):
    z&=M64; z=((z^(z>>32))*0x9E3779B97F4A7C15)&M64; z^=z>>29; z=(z*0xBF58476D1CE4E5B9)&M64; z^=z>>32; return z
def sim24(c,seed,rule,NJ=16,dpbits=7,W=8):
    """independent pure-Python negation-map DP rho (no batch inversion), escape rule 2: index+1, 5: dedicated escape jump (index NJ), 6: hash reseed from (x, escape count); returns (n, found, cost, cycle events)"""
    p,r,P=c["p"],c["r"],tuple(c["P"]); rng=random.Random(seed); n=rng.randrange(1,r); Q=mul(n,P,p); M=[]
    for _ in range(NJ+1):
        ma,mb=rng.randrange(1,r),rng.randrange(1,r); M.append((add(mul(ma,P,p),mul(mb,Q,p),p),ma,mb))
    def fresh():
        a,b=rng.randrange(1,r),rng.randrange(1,r); X=add(mul(a,P,p),mul(b,Q,p),p); X,a,b=canon_neg(X,a,b,r,p); return dict(X=X,a=a,b=b,h=[],steps=0,ovr=None,bx=X[0],bn=1,esc=0)
    walkers=[fresh() for _ in range(W)]; cost=W*RC; dp={}; mask=(1<<dpbits)-1; cyc=0
    while cost<60*math.sqrt(r):
        for i in range(W):
            w=walkers[i]; X=w["X"]; j=w["ovr"] if w["ovr"] is not None else (X[0]*2654435761>>7)%NJ; w["ovr"]=None
            Y=add(X,M[j][0],p); cost+=1
            if Y is None: walkers[i]=fresh(); cost+=RC; continue
            Y,a,b=canon_neg(Y,(w["a"]+M[j][1])%r,(w["b"]+M[j][2])%r,r,p)
            w["h"]=[(X,w["a"],w["b"])]+w["h"][:3]; w["X"],w["a"],w["b"]=Y,a,b; w["steps"]+=1
            if Y[0]&mask==0:
                if Y in dp and dp[Y][1]!=b:
                    a0,b0=dp[Y]; da,db=(a0-a)%r,(b-b0)%r
                    if db:
                        cand=da*pow(db,-1,r)%r
                        if mul(cand,P,p)==Q: return n,cand,cost,cyc
                    walkers[i]=fresh(); cost+=RC; continue
                dp.setdefault(Y,(a,b)); walkers[i]=fresh(); cost+=RC; continue
            k=0
            for kk in range(1,5):
                if kk<=len(w["h"]) and w["h"][kk-1][0][0]==Y[0]: k=kk; break
            if k:
                cyc+=1
                if rule==2: w["ovr"]=(j+1)%NJ
                elif rule==5: w["ovr"]=NJ
                else: w["esc"]+=1; w["ovr"]=mix(Y[0]^(w["esc"]*0xD6E8FEB86659FD93))%NJ
                w["h"]=[]; continue
            if Y[0]==w["bx"]: walkers[i]=fresh(); cost+=RC; continue
            if w["steps"]==w["bn"]: w["bx"]=Y[0]; w["bn"]*=2
            if w["steps"]>(8<<dpbits): walkers[i]=fresh(); cost+=RC
    return n,None,cost,cyc
def main():
    curves={b:json.load(open(os.path.join(H,"curves%d.json"%b))) for b in SIZES}
    ncert=0
    for cl in curves.values():
        for c in cl: certify(c); ncert+=1
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    cl=D["cell"]; C=D["cols"]; rows=[]; pos=0
    for ck in sorted(cl,key=lambda q:tuple(map(int,q.split(",")))):
        bits,rule=map(int,ck.split(",")); nt=cl[ck]["nt"]; db=cl[ck]["db"]
        for curve in range(20):
            for inst in range(nt):
                ad=64*C["a64"][pos]; rows.append(dict(bits=bits,rule=rule,curve=curve,inst=inst,adds=ad,restarts=C["rd"][pos]+(ad>>db),c1=C["c1"][pos],c2=C["c2"][pos],c3=C["c3"][pos],c4=C["c4"][pos],lc=C["lc"][pos],cp=C["cp"][pos],sv=C["sv"][pos])); pos+=1
    assert pos==len(C["a64"])==len(C["sv"])
    chk=0
    for x in rows[::37]:
        c=curves[x["bits"]][x["curve"]]; n=planted_n(c["r"],1000*x["bits"]+x["curve"]+1,x["inst"]); assert 0<n<c["r"] and mul(n,tuple(c["P"]),c["p"]) is not None; chk+=1
    out={"ok":True,"curves_certified":ncert,"solves":len(rows),"solved":sum(x["sv"] for x in rows),"planted_n_rechecked":chk}
    cells={}
    for x in rows: cells.setdefault((x["bits"],x["rule"]),[]).append(x)
    B=1000
    for b in SIZES:
        keys=[(x["curve"],x["inst"]) for x in sorted(cells[(b,2)],key=lambda y:(y["curve"],y["inst"]))]; out["pairs_%d"%b]=len(keys)
        for rule in RULES: assert [(x["curve"],x["inst"]) for x in sorted(cells[(b,rule)],key=lambda y:(y["curve"],y["inst"]))]==keys
        ref=sorted(cells[(b,2)],key=lambda y:(y["curve"],y["inst"])); groups={}
        for i,x in enumerate(ref): groups.setdefault(x["curve"],[]).append(i)
        sq=[math.sqrt(curves[b][x["curve"]]["r"]) for x in ref]; fa=[x["adds"]/q for x,q in zip(ref,sq)]; fw=[(x["adds"]+RC*x["restarts"])/q for x,q in zip(ref,sq)]
        for rule in RULES:
            v=sorted(cells[(b,rule)],key=lambda y:(y["curve"],y["inst"])); t="b%d_r%d"%(b,rule); a=[x["adds"]/q for x,q in zip(v,sq)]; w=[(x["adds"]+RC*x["restarts"])/q for x,q in zip(v,sq)]
            out[t+"_adds_over_sqrtr"]=round(mean(a),4); out[t+"_solved_frac"]=round(mean([x["sv"] for x in v]),4)
            r1,lo,hi=cluster_ratio(a,fa,groups,zlib.crc32(t.encode())%1000+1,B); out[t+"_ratio_a"]=round(r1,4); out[t+"_ratio_a_lo"]=round(lo,4); out[t+"_ratio_a_hi"]=round(hi,4)
            r1,lo,hi=cluster_ratio(w,fw,groups,zlib.crc32(t.encode())%1000+2,B); out[t+"_work_ratio_a"]=round(r1,4); out[t+"_work_ratio_a_lo"]=round(lo,4); out[t+"_work_ratio_a_hi"]=round(hi,4)
            for lag in (1,2,3,4):
                r1,lo,hi=cluster_ratio([x["c%d"%lag] for x in v],[x["adds"]/1e5 for x in v],groups,zlib.crc32(t.encode())%1000+10+lag,B); out[t+"_lag%d_per_1e5"%lag]=round(r1,2); out[t+"_lag%d_lo"%lag]=round(lo,2); out[t+"_lag%d_hi"%lag]=round(hi,2)
            r1,lo,hi=cluster_ratio([x["c1"]+x["c2"]+x["c3"]+x["c4"] for x in v],[x["adds"]/1e5 for x in v],groups,zlib.crc32(t.encode())%1000+20,B); out[t+"_cycles_per_1e5"]=round(r1,2); out[t+"_cycles_lo"]=round(lo,2); out[t+"_cycles_hi"]=round(hi,2)
            out[t+"_capped"]=round(mean([x["cp"] for x in v]),3); out[t+"_brent"]=round(mean([x["lc"] for x in v]),3); out[t+"_restarts"]=round(mean([x["restarts"] for x in v]),1)
    pyc=json.load(open(os.path.join(H,"curves24.json"))); okp=True; res={}
    for ci,c in enumerate(pyc):
        certify(c)
        for rule in RULES:
            for t in range(4):
                n,f,cost,cyc=sim24(c,100*ci+t+1,rule); okp=okp and f==n; res.setdefault(rule,[]).append((cost/math.sqrt(c["r"]),cyc))
    out["py24_solves"]=sum(len(v) for v in res.values()); out["py24_all_ok"]=okp
    for rule,v in sorted(res.items()): out["py24_r%d_cost"%rule]=round(mean([a for a,_ in v]),3); out["py24_r%d_cycles"%rule]=round(mean([b_ for _,b_ in v]),1)
    out["ok"]=bool(okp)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

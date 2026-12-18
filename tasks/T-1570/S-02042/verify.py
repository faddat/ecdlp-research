#!/usr/bin/env python3
"""Stdlib verifier for T-1570: orbit-invariant key u = x^3 versus canonical x key for the DP test and the jump index of the G6 class walk, J=256, 40/44/48 bits."""
import base64, gzip, json, math, os, random, zlib
H = os.path.dirname(os.path.abspath(__file__)); M64 = (1<<64)-1; RC = 11; SIZES = (40,44,48); KS = (10,); RULES = (0,1,2)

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
def sim24(c,seed,key,NJ=16,dpbits=7,W=8):
    """independent pure-Python G6 class walk (offset-1 cycle escape, no batch inversion) with key 0: x_can for DP test and index hash, 1: u = x^3 DP test and hash index, 2: u for DP test and index u mod J; returns (n, found, cost, post-DP steps, modal post-DP index count)"""
    p,r,P=c["p"],c["r"],tuple(c["P"]); rng=random.Random(seed); n=rng.randrange(1,r); Q=mul(n,P,p); M=[]
    for _ in range(NJ):
        ma,mb=rng.randrange(1,r),rng.randrange(1,r); M.append((add(mul(ma,P,p),mul(mb,Q,p),p),ma,mb))
    def fresh():
        a,b=rng.randrange(1,r),rng.randrange(1,r); X=add(mul(a,P,p),mul(b,Q,p),p); X,a,b=canon(X,a,b,c,False); return dict(X=X,a=a,b=b,h=[],steps=0,ovr=None,bx=X[0],bn=1,after=False)
    def dpv(x): return x if key==0 else pow(x,3,p)
    def jx(x):
        v=x if key==0 else pow(x,3,p)
        return (v*2654435761>>7)%NJ if key!=2 else v%NJ
    walkers=[fresh() for _ in range(W)]; cost=W*RC; dp={}; mask=(1<<dpbits)-1; hist={}; tot=0
    while cost<60*math.sqrt(r):
        for i in range(W):
            w=walkers[i]; X=w["X"]; j=w["ovr"] if w["ovr"] is not None else jx(X[0]); w["ovr"]=None
            if w["after"]: hist[j]=hist.get(j,0)+1; tot+=1; w["after"]=False
            Y=add(X,M[j][0],p); cost+=1
            if Y is None: walkers[i]=fresh(); cost+=RC; continue
            Y,a,b=canon(Y,(w["a"]+M[j][1])%r,(w["b"]+M[j][2])%r,c,False)
            w["h"]=[(X,w["a"],w["b"])]+w["h"][:3]; w["X"],w["a"],w["b"]=Y,a,b; w["steps"]+=1
            if dpv(Y[0])&mask==0:
                if Y in dp and dp[Y][1]!=b:
                    a0,b0=dp[Y]; da,db=(a0-a)%r,(b-b0)%r
                    if db:
                        cand=da*pow(db,-1,r)%r
                        if mul(cand,P,p)==Q: return n,cand,cost,tot,max(hist.values()) if hist else 0
                    walkers[i]=fresh(); cost+=RC; continue
                dp.setdefault(Y,(a,b)); w["after"]=True
            k=0
            for kk in range(1,5):
                if kk<=len(w["h"]) and w["h"][kk-1][0][0]==Y[0]: k=kk; break
            if k: w["ovr"]=(j+1)%NJ; w["h"]=[]; continue
            if Y[0]==w["bx"]: walkers[i]=fresh(); cost+=RC; continue
            if w["steps"]==w["bn"]: w["bx"]=Y[0]; w["bn"]*=2
            if w["steps"]>(32<<dpbits): walkers[i]=fresh(); cost+=RC
    return n,None,cost,tot,max(hist.values()) if hist else 0
def main():
    curves={b:json.load(open(os.path.join(H,"curves%d.json"%b))) for b in SIZES}
    ncert=0
    for cl in curves.values():
        for c in cl: certify(c); ncert+=1
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    cl=D["cell"]; C=D["cols"]; rows=[]; pos=0
    for ck in sorted(cl,key=lambda q:tuple(map(int,q.split(",")))):
        bits,k,rule=map(int,ck.split(",")); nt=cl[ck]["nt"]; db=cl[ck]["db"]
        for curve in range(20):
            for inst in range(nt):
                ad=64*C["a64"][pos]; dps=C["dd"][pos]+(ad>>db)
                rows.append(dict(bits=bits,k=k,rule=rule,curve=curve,inst=inst,adds=ad,dps=dps,pm=C["pm"][pos],pdp=dps-C["pd"][pos],lc=C["lc"][pos],z=C["z"][pos],u=C["u"][pos],cy=C["cy"][pos])); pos+=1
    assert pos==len(C["a64"])==len(C["dd"])==len(C["pm"])==len(C["pd"])==len(C["lc"])==len(C["z"])==len(C["u"])==len(C["cy"])
    chk=0
    for x in rows[::53]:
        c=curves[x["bits"]][x["curve"]]; n=planted_n(c["r"],1000*x["bits"]+x["curve"]+1,x["inst"]); assert 0<n<c["r"] and mul(n,tuple(c["P"]),c["p"]) is not None; chk+=1
    out={"ok":True,"curves_certified":ncert,"solves":len(rows),"planted_n_rechecked":chk}
    cells={}
    for x in rows: cells.setdefault((x["bits"],x["k"],x["rule"]),[]).append(x)
    B=1000
    for b in SIZES:
        for k in KS:
            keys=[(x["curve"],x["inst"]) for x in sorted(cells[(b,k,0)],key=lambda y:(y["curve"],y["inst"]))]; out["pairs_%d"%b]=len(keys)
            for rule in RULES: assert [(x["curve"],x["inst"]) for x in sorted(cells[(b,k,rule)],key=lambda y:(y["curve"],y["inst"]))]==keys
            ref=sorted(cells[(b,k,0)],key=lambda y:(y["curve"],y["inst"])); groups={}
            for i,x in enumerate(ref): groups.setdefault(x["curve"],[]).append(i)
            sq=[math.sqrt(curves[b][x["curve"]]["r"]) for x in ref]; fa=[x["adds"]/q for x,q in zip(ref,sq)]
            for rule in RULES:
                v=sorted(cells[(b,k,rule)],key=lambda y:(y["curve"],y["inst"])); t="b%d_k%d_r%d"%(b,k,rule); a=[x["adds"]/q for x,q in zip(v,sq)]
                out[t+"_adds_over_sqrtr"]=round(mean(a),4)
                r1,lo,hi=cluster_ratio(a,fa,groups,zlib.crc32(t.encode())%1000+1,B); out[t+"_ratio_hash"]=round(r1,4); out[t+"_ratio_hash_lo"]=round(lo,4); out[t+"_ratio_hash_hi"]=round(hi,4)
                r1,lo,hi=cluster_ratio([x["dps"] for x in v],[x["adds"] for x in v],groups,zlib.crc32(t.encode())%1000+2,B); out[t+"_dps_per_add_x2db"]=round(r1*(1<<cl["%d,%d,%d"%(b,k,rule)]["db"]),4); out[t+"_dps_lo"]=round(lo*(1<<cl["%d,%d,%d"%(b,k,rule)]["db"]),4); out[t+"_dps_hi"]=round(hi*(1<<cl["%d,%d,%d"%(b,k,rule)]["db"]),4)
                r1,lo,hi=cluster_ratio([x["pm"] for x in v],[max(1,x["pdp"]) for x in v],groups,zlib.crc32(t.encode())%1000+3,B); out[t+"_forced_rate"]=round(r1,4); out[t+"_forced_lo"]=round(lo,4); out[t+"_forced_hi"]=round(hi,4)
                r1,lo,hi=cluster_ratio([x["cy"] for x in v],[x["adds"]/1e5 for x in v],groups,zlib.crc32(t.encode())%1000+4,B); out[t+"_cycle_per_1e5"]=round(r1,2); out[t+"_cycle_lo"]=round(lo,2); out[t+"_cycle_hi"]=round(hi,2)
                out[t+"_post_dp_distinct_jumps"]=round(cl["%d,%d,%d"%(b,k,rule)]["pdist"]/len(v),1)
                nadd=sum(x["adds"] for x in v); fr=sum(x["lc"]+x["z"] for x in v)
                out[t+"_fruitless_events"]=fr; out[t+"_fruitless_per_1e6"]=round(1e6*fr/nadd,4); out[t+"_useless"]=sum(x["u"] for x in v)
            # minimum detectable ratio (80% power, 5% two-sided) from the half width of the CI of the hash rule against rule 1 (the widest of the pair contrasts)
        out["b%d_mde"%b]=round(max((out["b%d_k%d_r%d_ratio_hash_hi"%(b,k,r_)]-out["b%d_k%d_r%d_ratio_hash_lo"%(b,k,r_)])/2*2.8/1.96 for k in KS for r_ in (1,2)),4)
    pyc=json.load(open(os.path.join(H,"curves24.json"))); okp=True; res={}
    for ci,c in enumerate(pyc):
        certify(c)
        for rule in RULES:
            for t in range(4):
                n,f,cost,tot,mx=sim24(c,100*ci+t+1,rule); okp=okp and f==n; res.setdefault(rule,[]).append((cost/math.sqrt(c["r"]),mx/max(1,tot)))
    out["py24_solves"]=sum(len(v) for v in res.values()); out["py24_all_ok"]=okp
    for rule,v in sorted(res.items()): out["py24_r%d_cost"%rule]=round(mean([a for a,_ in v]),3); out["py24_r%d_forced_rate"%rule]=round(mean([b_ for _,b_ in v]),3)
    out["ok"]=bool(okp)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

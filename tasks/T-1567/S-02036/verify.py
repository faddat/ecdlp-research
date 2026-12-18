#!/usr/bin/env python3
"""Stdlib verifier for T-1567: jump-coefficient bit-length s versus additions and precomputation, G6 class walk (offset-1 cycle escape), J=256, 40/44/48 bits."""
import base64, gzip, json, math, os, random, zlib
H = os.path.dirname(os.path.abspath(__file__)); M64 = (1<<64)-1; RC = 11; SS = (8,12,16,20,24,0)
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
def stream(seed,t):
    s=[(seed*0xD1B54A32D192ED03 ^ ((t+1)*0x9E3779B97F4A7C15&M64))&M64]
    def sm():
        s[0]=(s[0]+0x9E3779B97F4A7C15)&M64; z=s[0]; z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M64; z=((z^(z>>27))*0x94D049BB133111EB)&M64; return z^(z>>31)
    return sm
def pmul_ops(k): return k.bit_length()+bin(k).count("1")-1      # non-trivial group operations of double-and-add (the C engine's pmul): one doubling per bit, one addition per set bit except the first
def jump_scalars(r,seed,t,NJ,s):
    sm=stream(seed,t); n=1+sm()%(r-1); jm=(r-1) if (s==0 or s>=62) else min((1<<s)-1,r-1); J=[]
    for _ in range(NJ): J.append((1+sm()%jm,1+sm()%jm))
    return n,J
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
def sim24(c,seed,s,NJ=16,dpbits=7,W=8):
    """independent pure-Python G6 class walk (offset-1 cycle escape, no batch inversion); coefficients below 2^s (s=0: full); returns (n, found, additions + 11 per restart)"""
    p,r,P=c["p"],c["r"],tuple(c["P"]); rng=random.Random(seed); n=rng.randrange(1,r); Q=mul(n,P,p); M=[]; jm=(r-1) if s==0 else min((1<<s)-1,r-1)
    for _ in range(NJ):
        ma,mb=1+rng.randrange(jm),1+rng.randrange(jm); M.append((add(mul(ma,P,p),mul(mb,Q,p),p),ma,mb))
    def fresh():
        a,b=rng.randrange(1,r),rng.randrange(1,r); X=add(mul(a,P,p),mul(b,Q,p),p); X,a,b=canon(X,a,b,c,False); return dict(X=X,a=a,b=b,h=[],steps=0,ovr=None,bx=X[0],bn=1)
    walkers=[fresh() for _ in range(W)]; cost=W*RC; dp={}; mask=(1<<dpbits)-1
    while cost<60*math.sqrt(r):
        for i in range(W):
            w=walkers[i]; X=w["X"]; j=w["ovr"] if w["ovr"] is not None else (X[0]*2654435761>>7)%NJ; w["ovr"]=None
            Y=add(X,M[j][0],p); cost+=1
            if Y is None: walkers[i]=fresh(); cost+=RC; continue
            Y,a,b=canon(Y,(w["a"]+M[j][1])%r,(w["b"]+M[j][2])%r,c,False)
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
            if k: w["ovr"]=(j+1)%NJ; w["h"]=[]; continue
            if Y[0]==w["bx"]: walkers[i]=fresh(); cost+=RC; continue
            if w["steps"]==w["bn"]: w["bx"]=Y[0]; w["bn"]*=2
            if w["steps"]>(8<<dpbits): walkers[i]=fresh(); cost+=RC
    return n,None,cost
def main():
    curves={b:json.load(open(os.path.join(H,"curves%d.json"%b))) for b in (40,44,48)}
    ncert=0
    for cl in curves.values():
        for c in cl: certify(c); ncert+=1
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    NJ=D["NJ"]; C=D["cols"]; cl=D["cell"]; rows=[]; pos=0
    for ck in sorted(cl,key=lambda q:tuple(map(int,q.split(",")))):
        bits,s=map(int,ck.split(",")); nt=cl[ck]["nt"]
        for curve in range(20):
            for inst in range(nt):
                rows.append(dict(bits=bits,s=s,curve=curve,inst=inst,adds=64*C["a64"][pos],restarts=C["rs"][pos])); pos+=1
    assert pos==len(C["a64"])
    # (1) regenerate every instance and every jump table scalar from the splitmix stream; recompute the precomputation operation count exactly
    npre=0; nn=0
    for x in rows:
        c=curves[x["bits"]][x["curve"]]; seed=1000*x["bits"]+x["curve"]+1; n,J=jump_scalars(c["r"],seed,x["inst"],NJ,x["s"])
        if x["s"]==0: assert n==D["n"]["%d,%d,%d"%(x["bits"],x["curve"],x["inst"])]; nn+=1
        x["pre"]=sum(pmul_ops(a)+pmul_ops(b)+1 for a,b in J); npre+=1
        if x["s"]: assert max(max(a,b) for a,b in J)<(1<<x["s"])
    for ck,c in cl.items():
        b_,s_=map(int,ck.split(",")); assert sum(x["pre"] for x in rows if x["bits"]==b_ and x["s"]==s_)==c["pre"]   # the C engine's counted group operations of the table build equal the recomputed count
    # (2) the planted scalars are points of the group: [n]P recomputed for a sample of instances
    chk=0
    for key in sorted(D["n"])[::7]:
        b,i,t=map(int,key.split(",")); c=curves[b][i]; assert 0<D["n"][key]<c["r"] and mul(D["n"][key],tuple(c["P"]),c["p"]) is not None; chk+=1
    out={"ok":True,"curves_certified":ncert,"solves":len(rows),"pre_counts_recomputed":npre,"planted_n_rechecked":chk}
    cells={}
    for x in rows: cells.setdefault((x["bits"],x["s"]),[]).append(x)
    for b in (40,44,48):
        out["pairs_%d"%b]=len(cells[(b,0)]); keys=[(x["curve"],x["inst"]) for x in sorted(cells[(b,0)],key=lambda y:(y["curve"],y["inst"]))]
        for s in SS: assert [(x["curve"],x["inst"]) for x in sorted(cells[(b,s)],key=lambda y:(y["curve"],y["inst"]))]==keys
    B=1000
    for b in (40,44,48):
        full=sorted(cells[(b,0)],key=lambda y:(y["curve"],y["inst"])); groups={}
        for i,x in enumerate(full): groups.setdefault(x["curve"],[]).append(i)
        sq=[math.sqrt(curves[b][x["curve"]]["r"]) for x in full]; fa=[x["adds"]/q for x,q in zip(full,sq)]; fw=[(x["adds"]+RC*x["restarts"]+x["pre"])/q for x,q in zip(full,sq)]
        thr_pt=None; thr_ci=None
        for s in SS:
            v=sorted(cells[(b,s)],key=lambda y:(y["curve"],y["inst"])); t="b%d_s%d"%(b,s); a=[x["adds"]/q for x,q in zip(v,sq)]; w=[(x["adds"]+RC*x["restarts"]+x["pre"])/q for x,q in zip(v,sq)]
            out[t+"_adds_over_sqrtr"]=round(mean(a),4)
            r1,lo,hi=cluster_ratio(a,fa,groups,zlib.crc32(t.encode())%1000+1,B); out[t+"_ratio_full"]=round(r1,4); out[t+"_ratio_full_lo"]=round(lo,4); out[t+"_ratio_full_hi"]=round(hi,4)
            r1,lo,hi=cluster_ratio(w,fw,groups,zlib.crc32(t.encode())%1000+2,B); out[t+"_total_ratio_full"]=round(r1,4); out[t+"_total_ratio_full_lo"]=round(lo,4); out[t+"_total_ratio_full_hi"]=round(hi,4)
            out[t+"_pre_ops"]=round(mean([x["pre"] for x in v]),1); out[t+"_pre_over_adds"]=round(sum(x["pre"] for x in v)/sum(x["adds"] for x in v),5)
            cc=cl["%d,%d"%(b,s)]; nv=len(v)
            out[t+"_restarts"]=round(mean([x["restarts"] for x in v]),1); out[t+"_longcyc"]=round(cc["lc"]/nv,4); out[t+"_capped"]=round(cc["cp"]/nv,3); out[t+"_zerodx"]=round(cc["z"]/nv,4); out[t+"_useless"]=round(cc["u"]/nv,4); out[t+"_dps"]=round(cc["dp"]/nv,1); out[t+"_cycle_events"]=round(cc["cy"]/nv,2); out[t+"_cycle_per_1e6"]=round(1e6*cc["cy"]/sum(x["adds"] for x in v),2)
            out[t+"_fruitless_per_1e6"]=round(1e6*(cc["lc"]+cc["cp"]+cc["z"])/sum(x["adds"] for x in v),3)
            if s!=0:
                if thr_pt is None and r1 is not None and mean(a)<=1.05*mean(fa): thr_pt=s
        # smallest s (ascending) with point ratio <=1.05, and smallest s with ratio CI upper <= 1.05 and every larger s as well
        for s in SS:
            if s and out["b%d_s%d_ratio_full"%(b,s)]<=1.05 and all(out["b%d_s%d_ratio_full"%(b,q)]<=1.05 for q in SS if q>s): out["b%d_smallest_s_point_within5"%b]=s; break
        else: out["b%d_smallest_s_point_within5"%b]=-1
        for s in SS:
            if s and out["b%d_s%d_ratio_full_hi"%(b,s)]<=1.05 and all(out["b%d_s%d_ratio_full_hi"%(b,q)]<=1.05 for q in SS if q>s): out["b%d_smallest_s_ci_within5"%b]=s; break
        else: out["b%d_smallest_s_ci_within5"%b]=-1
    pyc=json.load(open(os.path.join(H,"curves24.json"))); okp=True; res={}
    for ci,c in enumerate(pyc):
        certify(c)
        for s in (4,8,12,0):
            for t in range(4):
                n,f,cost=sim24(c,100*ci+t+1,s); okp=okp and f==n; res.setdefault(s,[]).append(cost/math.sqrt(c["r"]))
    out["py24_solves"]=sum(len(v) for v in res.values()); out["py24_all_ok"]=okp
    for s,v in sorted(res.items()): out["py24_s%d_cost"%s]=round(mean(v),3)
    out["ok"]=bool(okp)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

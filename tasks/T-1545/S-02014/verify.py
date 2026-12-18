#!/usr/bin/env python3
"""Stdlib verifier for T-1545: trail replay (store walker seed + step count instead of the scalar pair (a,b)) in plain r-adding DP rho."""
import base64, gzip, json, math, os, random, zlib
H = os.path.dirname(os.path.abspath(__file__)); M64 = (1<<64)-1; RC = 11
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
    p,b,r,P=c["p"],c["b"],c["r"],tuple(c["P"])
    assert isprime(p) and isprime(r) and p%3==1 and (P[1]**2-P[0]**3-b)%p==0
    assert abs(p+1-r)<=2*math.isqrt(p)+1 and r>4*math.isqrt(p)+2 and mul(r,P,p) is None
def mix(z):
    z=(z+0x9E3779B97F4A7C15)&M64; z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M64; z=((z^(z>>27))*0x94D049BB133111EB)&M64; return z^(z>>31)
def start_scalars(sd,r): return 1+mix(sd^0xA5A5A5A5A5A5A5A5)%(r-1), 1+mix(sd^0x5A5A5A5A5A5A5A5A)%(r-1)
def jidx(x,p,NJ): return (((((x<<64)%p)*0x9E3779B97F4A7C15)&M64)*NJ)>>64          # index from the Montgomery form of x (as in the C engine)
def instance(c,seed,t,NJ):
    """n and the jump table of instance t, regenerated from the splitmix stream"""
    p,r,P=c["p"],c["r"],tuple(c["P"]); s=[(seed*0xD1B54A32D192ED03 ^ ((t+1)*0x9E3779B97F4A7C15&M64))&M64]
    def sm():
        s[0]=(s[0]+0x9E3779B97F4A7C15)&M64; z=s[0]; z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M64; z=((z^(z>>27))*0x94D049BB133111EB)&M64; return z^(z>>31)
    n=1+sm()%(r-1); Q=mul(n,P,p); J=[]
    for _ in range(NJ):
        ma=1+sm()%(r-1); mb=1+sm()%(r-1); J.append((add(mul(ma,P,p),mul(mb,Q,p),p),ma,mb))
    return n,Q,J
def replay(c,Q,J,sd,steps):
    p,r,P=c["p"],c["r"],tuple(c["P"]); a,b=start_scalars(sd,r); X=add(mul(a,P,p),mul(b,Q,p),p); NJ=len(J)
    for _ in range(steps):
        M,ma,mb=J[jidx(X[0],p,NJ)]; X=add(X,M,p); a=(a+ma)%r; b=(b+mb)%r
    return X,a,b
def mean(v): return sum(v)/len(v)
def cluster_ratio(num,den,groups,seed,B=1000):
    """ratio of sums with a cluster bootstrap: resample curves, then instances inside each resampled curve"""
    gl=sorted(groups); rng=random.Random(seed); out=[]
    for _ in range(B):
        sn=sd=0.0
        for _g in gl:
            m=groups[gl[int(rng.random()*len(gl))]]
            for _i in m:
                i=m[int(rng.random()*len(m))]; sn+=num[i]; sd+=den[i]
        out.append(sn/sd)
    out.sort(); return sum(num)/sum(den),out[int(.025*B)],out[int(.975*B)]
def sim24(c,seed,cap,NJ=16,dpbits=5,W=4):
    """independent pure-Python implementation of the seed+steps DP rho (no batch inversion), returns (n, k found, replay additions, total additions)"""
    p,r,P=c["p"],c["r"],tuple(c["P"]); rng=random.Random(seed); n=rng.randrange(1,r); Q=mul(n,P,p); J=[]
    for _ in range(NJ):
        ma,mb=rng.randrange(1,r),rng.randrange(1,r); J.append((add(mul(ma,P,p),mul(mb,Q,p),p),ma,mb))
    ctr=[0]
    def fresh():
        ctr[0]+=1; sd=mix(seed*7919+ctr[0]); a,b=start_scalars(sd,r); return [add(mul(a,P,p),mul(b,Q,p),p),sd,0]
    ws=[fresh() for _ in range(W)]; tab={}; mask=(1<<dpbits)-1; adds=W*RC; maxlen=(cap if cap else 8)<<dpbits; rep=0
    while adds<60*math.sqrt(r):
        for i in range(W):
            X,sd,st=ws[i]; M=J[jidx(X[0],p,NJ)][0]
            if X[0]==M[0]: ws[i]=fresh(); adds+=RC; continue
            X=add(X,M,p); st+=1; adds+=1; ws[i]=[X,sd,st]
            if X[0]&mask==0:
                if X in tab and tab[X][0]!=sd:
                    o=tab[X]; rep+=o[1]+st+2*RC
                    (X1,a1,b1)=replay(c,Q,J,o[0],o[1]); (X2,a2,b2)=replay(c,Q,J,sd,st); assert X1==X2==X
                    db=(b2-b1)%r
                    if db and (a1-a2)*pow(db,-1,r)%r==n: return n,n,rep,adds+rep
                elif X not in tab: tab[X]=(sd,st)
                if not cap: ws[i]=fresh(); adds+=RC; continue
            if st>=maxlen: ws[i]=fresh(); adds+=RC
    return n,None,rep,adds+rep
def main():
    curves={b:json.load(open(os.path.join(H,"curves%d.json"%b))) for b in (36,40,44)}
    ncert=0
    for cl in curves.values():
        for c in cl: certify(c); ncert+=1
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    NJ=D["NJ"]; cl=D["cell"]; C=D["cols"]; rows=[]; pos=0; maxr={}
    for ck in sorted(cl,key=lambda q:tuple(map(int,q.split(",")))):
        bits,k,cap=map(int,ck.split(",")); cnt=cl[ck]["cnt"]; nt=cnt//20; assert nt*20==cnt; maxr[(bits,k,cap)]=cl[ck]["maxrestarts"]
        for curve in range(20):
            for inst in range(nt):
                rows.append(dict(bits=bits,k=k,cap=cap,db=cl[ck]["db"],curve=curve,inst=inst,seed=1000*bits+curve+1,w0=C["w0"][pos],dps=C["dps"][pos],repadds=C["rep"][pos],sl=C["sl"][pos])); pos+=1
    assert pos==len(C["w0"])==len(C["dps"])==len(C["rep"])==len(C["sl"])
    for x in rows: x["n"]=D["n"]["%d,%d,%d"%(x["bits"],x["curve"],x["inst"])]
    cells={}
    for x in rows:
        c=curves[x["bits"]][x["curve"]]; assert 0<x["n"]<c["r"] and x["repadds"]>=x["sl"]+22 and x["w0"]>0
        cells.setdefault((x["bits"],x["k"],x["cap"]),[]).append(x)
    # (1) re-derive instance (n, jump table) and replay the stored collision trails independently in Python (samples with short trails, every cell with at least one)
    nrep=0; per={}; ncells=set()
    for sm in D["samples"]:
        bits,k,cap,curve,inst,s1,s2,sd1,sd2=sm; sd1=int(sd1); sd2=int(sd2); c=curves[bits][curve]; seed=1000*bits+curve+1
        if (bits,curve,inst) not in per: per[(bits,curve,inst)]=instance(c,seed,inst,NJ)
        n,Q,J=per[(bits,curve,inst)]; assert n==D["n"]["%d,%d,%d"%(bits,curve,inst)]
        (X1,a1,b1)=replay(c,Q,J,sd1,s1); (X2,a2,b2)=replay(c,Q,J,sd2,s2); assert X1==X2 and (b2-b1)%c["r"]
        kk=(a1-a2)*pow((b2-b1)%c["r"],-1,c["r"])%c["r"]; assert kk==n and mul(kk,tuple(c["P"]),c["p"])==Q; nrep+=1; ncells.add((bits,k,cap))
    out={"ok":True,"curves_certified":ncert,"solves":len(rows),"python_replays_verified":nrep,"cells_with_python_replay":len(ncells),"cells":len(cells)}
    # (2) statistics
    bp={b:max(c["p"].bit_length() for c in curves[b]) for b in curves}; br={b:max(c["r"].bit_length() for c in curves[b]) for b in curves}
    for b in (36,40,44): out["pairs_%d"%b]=len(cells[(b,10,0)])
    base={}   # cap 0 rows per (bits,k) keyed by instance
    for (b,k,cap),v in cells.items():
        if cap==0: base[(b,k)]={(x["curve"],x["inst"]):x for x in v}
    B=1000
    for key in sorted(cells):
        b,k,cap=key; v=sorted(cells[key],key=lambda y:(y["curve"],y["inst"])); tag="b%d_k%d_c%d"%key
        groups={}
        for i,x in enumerate(v): groups.setdefault(x["curve"],[]).append(i)
        w0=[x["w0"] for x in v]; rp=[x["repadds"] for x in v]
        bs=base[(b,k)]; ref=[bs[(x["curve"],x["inst"])] for x in v]; wref=[y["w0"] for y in ref]
        db=v[0]["db"]; maxlen=(cap if cap else 8)<<db
        abits=bp[b]+1+2*br[b]; seedbits=max(1,maxr[key].bit_length()); stepbits=maxlen.bit_length(); sbits=bp[b]+1+seedbits+stepbits
        r1,lo,hi=cluster_ratio(rp,w0,groups,zlib.crc32(tag.encode())%1000+1,B); out[tag+"_repfrac"]=round(r1,5); out[tag+"_repfrac_lo"]=round(lo,5); out[tag+"_repfrac_hi"]=round(hi,5)
        tot=[a+b_ for a,b_ in zip(w0,rp)]
        r1,lo,hi=cluster_ratio(tot,wref,groups,zlib.crc32(tag.encode())%1000+2,B); out[tag+"_work_vs_ab"]=round(r1,4); out[tag+"_work_vs_ab_lo"]=round(lo,4); out[tag+"_work_vs_ab_hi"]=round(hi,4)
        dpn=[x["dps"]*sbits for x in v]; dpd=[y["dps"]*abits for y in ref]
        r1,lo,hi=cluster_ratio(dpn,dpd,groups,zlib.crc32(tag.encode())%1000+3,B); out[tag+"_mem_ratio"]=round(r1,4); out[tag+"_mem_ratio_lo"]=round(lo,4); out[tag+"_mem_ratio_hi"]=round(hi,4)
        out[tag+"_bits_ab"]=abits; out[tag+"_bits_seed"]=sbits; out[tag+"_bytes_ab"]=(abits+7)//8; out[tag+"_bytes_seed"]=(sbits+7)//8
        out[tag+"_replay_len_mean"]=round(mean([x["sl"] for x in v]),1); out[tag+"_unit_2pow_db"]=1<<db
        out[tag+"_dps_mean"]=round(mean([x["dps"] for x in v]),1); out[tag+"_work_over_sqrtr"]=round(sum(w0)/sum(math.sqrt(curves[b][x["curve"]]["r"]) for x in v),4)
    # (3) independent pure-Python implementation on 24-bit curves
    pyc=json.load(open(os.path.join(H,"curves24.json"))); okp=True; res={}
    for ci,c in enumerate(pyc):
        certify(c)
        for cap in (0,4):
            for t in range(5):
                n,f,rep,tot=sim24(c,100*ci+t+1,cap); okp=okp and f==n; res.setdefault(cap,[]).append((rep,tot))
    out["py24_solves"]=sum(len(v) for v in res.values()); out["py24_all_ok"]=okp
    for cap,v in sorted(res.items()): out["py24_cap%d_repfrac"%cap]=round(sum(a for a,_ in v)/sum(b for _,b in v),4)
    out["ok"]=bool(okp)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

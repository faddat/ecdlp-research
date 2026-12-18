#!/usr/bin/env python3
"""Stdlib verifier for T-1581: total-work inflation of plain r-adding DP rho versus the number of lockstep walkers W, J=64, 40 and 44 bits."""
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
    p,b,r,P=c["p"],c["b"],c["r"],tuple(c["P"])
    assert isprime(p) and isprime(r) and p%3==1 and (P[1]**2-P[0]**3-b)%p==0
    assert abs(p+1-r)<=2*math.isqrt(p)+1 and r>4*math.isqrt(p)+2 and mul(r,P,p) is None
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
def sim24(c,seed,W,NJ=16,dpbits=5):
    """independent pure-Python plain DP rho with W lockstep walkers restarted at every DP (no batch inversion): returns (n, found, additions + 11 per restart)"""
    p,r,P=c["p"],c["r"],tuple(c["P"]); rng=random.Random(seed); n=rng.randrange(1,r); Q=mul(n,P,p); J=[]
    for _ in range(NJ):
        ma,mb=rng.randrange(1,r),rng.randrange(1,r); J.append((add(mul(ma,P,p),mul(mb,Q,p),p),ma,mb))
    def fresh():
        a,b=rng.randrange(1,r),rng.randrange(1,r); return [add(mul(a,P,p),mul(b,Q,p),p),a,b,0]
    ws=[fresh() for _ in range(W)]; tab={}; cost=W*RC; mask=(1<<dpbits)-1
    while cost<60*math.sqrt(r):
        for i in range(W):
            X,a,b,st=ws[i]; M,ma,mb=J[(X[0]*0x9E3779B97F4A7C15&M64)*NJ>>64]
            if X[0]==M[0]: ws[i]=fresh(); cost+=RC; continue
            X=add(X,M,p); a=(a+ma)%r; b=(b+mb)%r; st+=1; cost+=1; ws[i]=[X,a,b,st]
            if X[0]&mask==0:
                if X in tab and tab[X][1]!=b:
                    a1,b1=tab[X]; k=(a1-a)*pow((b-b1)%r,-1,r)%r
                    if k==n: return n,n,cost
                else: tab[X]=(a,b)
                ws[i]=fresh(); cost+=RC
            elif st>8<<dpbits: ws[i]=fresh(); cost+=RC
    return n,None,cost
def main():
    curves={b:json.load(open(os.path.join(H,"curves%d.json"%b))) for b in (40,44)}
    ncert=0
    for cl in curves.values():
        for c in cl: certify(c); ncert+=1
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    cl=D["cell"]; C=D["cols"]; rows=[]; pos=0; WS=(1,4,16,64,256)
    for ck in sorted(cl,key=lambda q:tuple(map(int,q.split(",")))):
        bits,W=map(int,ck.split(",")); nt=cl[ck]["nt"]; db=cl[ck]["db"]
        for curve in range(20):
            for inst in range(nt):
                ad=W*C["aw"][pos]; rows.append(dict(bits=bits,W=W,curve=curve,inst=inst,adds=ad,restarts=C["rd"][pos]+(ad>>db),dps=C["dd"][pos]+(ad>>db),useless=C["u"][pos])); pos+=1
    assert pos==len(C["aw"])==len(C["rd"])==len(C["dd"])==len(C["u"])
    chk=0
    for x in rows[::41]:
        c=curves[x["bits"]][x["curve"]]; n,J=jump_scalars(c["r"],1000*x["bits"]+x["curve"]+1,x["inst"],64,0); assert 0<n<c["r"] and mul(n,tuple(c["P"]),c["p"]) is not None; chk+=1
    out={"ok":True,"curves_certified":ncert,"solves":len(rows),"planted_n_rechecked":chk}
    cells={}
    for x in rows: cells.setdefault((x["bits"],x["W"]),[]).append(x)
    B=1000
    for b in (40,44):
        keys=[(x["curve"],x["inst"]) for x in sorted(cells[(b,16)],key=lambda y:(y["curve"],y["inst"]))]; out["pairs_%d"%b]=len(keys)
        for W in WS: assert [(x["curve"],x["inst"]) for x in sorted(cells[(b,W)],key=lambda y:(y["curve"],y["inst"]))]==keys
        ref=sorted(cells[(b,16)],key=lambda y:(y["curve"],y["inst"])); groups={}
        for i,x in enumerate(ref): groups.setdefault(x["curve"],[]).append(i)
        sq=[math.sqrt(curves[b][x["curve"]]["r"]) for x in ref]; fa=[x["adds"]/q for x,q in zip(ref,sq)]; fw=[(x["adds"]+RC*x["restarts"])/q for x,q in zip(ref,sq)]
        db=cl["%d,16"%b]["db"]; out["b%d_dp_spacing_over_sqrtr"%b]=round((1<<db)/mean(sq),6)
        for W in WS:
            v=sorted(cells[(b,W)],key=lambda y:(y["curve"],y["inst"])); t="b%d_W%d"%(b,W); a=[x["adds"]/q for x,q in zip(v,sq)]; w=[(x["adds"]+RC*x["restarts"])/q for x,q in zip(v,sq)]
            out[t+"_adds_over_sqrtr"]=round(mean(a),4)
            r1,lo,hi=cluster_ratio(a,fa,groups,zlib.crc32(t.encode())%1000+1,B); out[t+"_ratio_w16"]=round(r1,4); out[t+"_ratio_w16_lo"]=round(lo,4); out[t+"_ratio_w16_hi"]=round(hi,4)
            r1,lo,hi=cluster_ratio(w,fw,groups,zlib.crc32(t.encode())%1000+2,B); out[t+"_work_ratio_w16"]=round(r1,4); out[t+"_work_ratio_w16_lo"]=round(lo,4); out[t+"_work_ratio_w16_hi"]=round(hi,4)
            out[t+"_dps"]=round(mean([x["dps"] for x in v]),1); out[t+"_restarts"]=round(mean([x["restarts"] for x in v]),1)
            out[t+"_inflation_pred"]=round(W*(1<<db)/2/mean(sq)/1.0,4)   # expected lost partial trails: about W * 2^DB / 2 additions in flight, in units of sqrt(r)
            nsc=cl["%d,%d"%(b,W)]["nsc"]; ca={}
            for x in v: ca[x["curve"]]=ca.get(x["curve"],0)+x["adds"]
            per=[nsc[i]*1000.0/ca[i] for i in range(20)]; out[t+"_ns_per_step"]=round(1000.0*sum(nsc)/sum(ca.values()),1)
            rng=random.Random(5+W); bs=sorted(sum(nsc[i] for i in ix)*1000.0/sum(ca[i] for i in ix) for ix in ([int(rng.random()*20) for _ in range(20)] for _ in range(B)))
            out[t+"_ns_per_step_lo"]=round(bs[int(.025*B)],1); out[t+"_ns_per_step_hi"]=round(bs[int(.975*B)],1)
            out[t+"_useless"]=sum(x["useless"] for x in v)
        base=[mean([x["adds"]/q for x,q in zip(sorted(cells[(b,W)],key=lambda y:(y["curve"],y["inst"])),sq)]) for W in WS]
    pyc=json.load(open(os.path.join(H,"curves24.json"))); okp=True; res={}
    for ci,c in enumerate(pyc):
        certify(c)
        for W in WS[:4]:
            for t in range(6):
                n,f,cost=sim24(c,100*ci+t+1,W); okp=okp and f==n; res.setdefault(W,[]).append(cost/math.sqrt(c["r"]))
    out["py24_solves"]=sum(len(v) for v in res.values()); out["py24_all_ok"]=okp
    for W,v in sorted(res.items()): out["py24_W%d_cost"%W]=round(mean(v),3)
    out["ok"]=bool(okp)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

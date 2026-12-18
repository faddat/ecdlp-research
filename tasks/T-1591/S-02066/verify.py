#!/usr/bin/env python3
"""Stdlib verifier for T-1570: orbit-invariant key u = x^3 versus canonical x key for the DP test and the jump index of the G6 class walk, J=256, 40/44/48 bits."""
import base64, gzip, json, math, os, random, zlib
H = os.path.dirname(os.path.abspath(__file__)); M64 = (1<<64)-1; RC = 11; SIZES = (40,44,48); TYPES = ('pm','generic')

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

def bootstrap(P,G,groups,seed,B=1000):
    """paired cluster bootstrap (curves, then targets within curve) of three ratios pm/generic; rows are (adds/sqrt r, dps, cycles, adds)"""
    gl=sorted(groups); rng=random.Random(seed); res=([],[],[])
    for _ in range(B):
        sp=[0.0]*4; sg=[0.0]*4
        for _g in gl:
            m=groups[gl[int(rng.random()*len(gl))]]
            for _i in m:
                i=m[int(rng.random()*len(m))]; p=P[i]; g=G[i]
                for q in range(4): sp[q]+=p[q]; sg[q]+=g[q]
        res[0].append(sp[0]/sg[0]); res[1].append(sp[1]/sg[1]); res[2].append((sp[2]/sp[3])/(sg[2]/sg[3]))
    return res
def ci(v,B=1000):
    v=sorted(v); return v[int(.025*B)],v[int(.975*B)]
def chi2(obs,exp):
    assert all(o==0 for o,e in zip(obs,exp) if e<=0)
    return sum((o-e)**2/e for o,e in zip(obs,exp) if e>1e-12)
def chi2_two(a,b):
    na=sum(a); nb=sum(b); s=0.0
    for x,y in zip(a,b):
        t=x+y
        if t: s+=(x*math.sqrt(nb/na)-y*math.sqrt(na/nb))**2/t
    return s
def surv(m):
    """P(min(x,beta x,beta^2 x)/p > m): x1,x2 uniform and x3 = -x1-x2 mod p (1+beta+beta^2 = 0), exact piecewise formula"""
    if m<=1/3: return 1-3*m+3*m*m
    if m<=.5: return (1-m)**2-(1-2*m)**2/2-m*m/2
    if m<=2/3: return (2-3*m)**2/2
    return 0.0
def min3_mass(nb=256):
    return [surv(i/nb)-surv((i+1)/nb) for i in range(nb)]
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
    curves={(t,b):json.load(open(os.path.join(H,"%s%d.json"%(t,b)))) for t in TYPES for b in SIZES}
    ncert=0
    for cl in curves.values():
        for c in cl: certify(c); ncert+=1
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    cl=D["cell"]; C=D["cols"]; rows={}; pos=0
    for b in SIZES:
        for t in sorted(TYPES):
            ce=cl["%s,%d"%(t,b)]; nt=ce["nt"]; db=ce["db"]
            rs=sorted(c["r"] for c in curves[(t,b)]); assert db==int(math.log2(math.sqrt(rs[len(rs)//2])))-10
            L=[]
            for curve in range(20):
                for inst in range(nt):
                    ad=64*C["a64"][pos]; dps=C["dd"][pos]+(ad>>db); assert C["ok"][pos]==1
                    L.append(dict(curve=curve,inst=inst,adds=ad,dps=dps,rs=C["rs"][pos],cy=C["cy"][pos],lc=C["lc"][pos])); pos+=1
            rows[(t,b)]=L
    assert pos==len(C["a64"])
    chk=0
    for (t,b),L in rows.items():
        for x in L[::97]:
            c=curves[(t,b)][x["curve"]]; n=planted_n(c["r"],1000*b+x["curve"]+1,x["inst"]); assert 0<n<c["r"] and mul(n,tuple(c["P"]),c["p"]) is not None; chk+=1
    out={"ok":True,"curves_certified":ncert,"solves":pos,"all_k_verified":True,"planted_n_rechecked":chk}
    for b in SIZES:
        a={}
        for t in TYPES:
            out["%s%d_dpbits"%(t,b)]=cl["%s,%d"%(t,b)]["db"]; L=rows[(t,b)]; a[t]=[(x["adds"]/math.sqrt(curves[(t,b)][x["curve"]]["r"]),x["dps"],x["cy"],x["adds"]) for x in L]
            nadd=sum(x["adds"] for x in L)
            out["%s%d_adds_over_sqrtr"%(t,b)]=round(sum(v[0] for v in a[t])/len(L),4)
            out["%s%d_dps_per_solve"%(t,b)]=round(sum(v[1] for v in a[t])/len(L),2)
            out["%s%d_cycles_per_1e5"%(t,b)]=round(1e5*sum(v[2] for v in a[t])/nadd,2)
            out["%s%d_fruitless_per_1e6"%(t,b)]=round(1e6*sum(x["lc"] for x in L)/nadd,4)
        out["pairs_%d"%b]=len(rows[("pm",b)]); assert [(x["curve"],x["inst"]) for x in rows[("pm",b)]]==[(x["curve"],x["inst"]) for x in rows[("generic",b)]]
        groups={}
        for i,x in enumerate(rows[("pm",b)]): groups.setdefault(x["curve"],[]).append(i)
        ra,rd,rc=bootstrap(a["pm"],a["generic"],groups,zlib.crc32(("bs%d"%b).encode()))
        sp=[sum(v[q] for v in a["pm"]) for q in range(4)]; sg=[sum(v[q] for v in a["generic"]) for q in range(4)]
        for nm,pt,vs in (("adds",sp[0]/sg[0],ra),("dps",sp[1]/sg[1],rd),("cycles",(sp[2]/sp[3])/(sg[2]/sg[3]),rc)):
            lo,hi=ci(vs); out["ratio_%s_%d"%(nm,b)]=round(pt,4); out["ratio_%s_%d_lo"%(nm,b)]=round(lo,4); out["ratio_%s_%d_hi"%(nm,b)]=round(hi,4)
        # chi-square of DP x-coordinate bits
        H_=D["hist"]; mass=min3_mass()
        for t in TYPES:
            lo_=H_["%s,%d"%(t,b)]["low"]; hi_=H_["%s,%d"%(t,b)]["high"]; n1=sum(lo_); n2=sum(hi_); assert n1==n2
            out["%s%d_dp_total"%(t,b)]=n1
            out["%s%d_chi2_low"%(t,b)]=round(chi2(lo_,[n1/256]*256),1); out["%s%d_chi2_high_orbit"%(t,b)]=round(chi2(hi_,[n2*m for m in mass]),1)
        pl=H_["pm,%d"%b]["low"]; gl_=H_["generic,%d"%b]["low"]; ph=H_["pm,%d"%b]["high"]; gh=H_["generic,%d"%b]["high"]
        out["homog_low_%d"%b]=round(chi2_two(pl,gl_),1); out["homog_high_%d"%b]=round(chi2_two(ph,gh),1)
    out["chi2_df_low"]=255; out["chi2_df_high_orbit"]=sum(1 for m in min3_mass() if m>1e-12)-1
    res={}; okp=True
    for t,f in (("pm","pm24.json"),("generic","curves24.json")):
        for ci_,c in enumerate(json.load(open(os.path.join(H,f)))[:3]):
            certify(c)
            for tt in range(4):
                n,fd,cost,tot,mx=sim24(c,100*ci_+tt+1,0); okp=okp and fd==n; res.setdefault(t,[]).append(cost/math.sqrt(c["r"]))
    out["py24_solves"]=sum(len(v) for v in res.values()); out["py24_all_ok"]=okp
    for t,v in res.items(): out["py24_%s_cost"%t]=round(mean(v),3)
    out["ok"]=bool(okp)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

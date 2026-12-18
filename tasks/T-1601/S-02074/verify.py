#!/usr/bin/env python3
"""Stdlib verifier for T-1601: unit-closed jump table (128 base + phi, phi^2 images, J=384) versus 384 independent jumps, G6 class walk, 44 and 48 bits, W=16."""
import base64, gzip, json, math, os, random, zlib
H = os.path.dirname(os.path.abspath(__file__)); M64 = (1<<64)-1; RC = 11; SIZES = (44,48)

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

def pmul_ops(k): return k.bit_length()+bin(k).count("1")-1
def bootstrap(Pm,Gm,groups,seed,B=1000):
    """paired cluster bootstrap (curves, then targets within curve): returns lists of resampled column-sum vectors for table 0 (independent) and 1 (closed)"""
    gl=sorted(groups); rng=random.Random(seed); out=[]
    nc=len(Pm[0])
    for _ in range(B):
        s0=[0.0]*nc; s1=[0.0]*nc
        for _g in gl:
            m=groups[gl[int(rng.random()*len(gl))]]
            for _i in m:
                i=m[int(rng.random()*len(m))]; p=Pm[i]; g=Gm[i]
                for q in range(nc): s0[q]+=p[q]; s1[q]+=g[q]
        out.append((s0,s1))
    return out
def ci(v,B=1000):
    v=sorted(v); return v[int(.025*B)],v[int(.975*B)]
def sim24(c,seed,key,NJ=24,dpbits=7,W=8,closed=0):
    """independent pure-Python G6 class walk (offset-1 cycle escape, no batch inversion) with key 0: x_can for DP test and index hash, 1: u = x^3 DP test and hash index, 2: u for DP test and index u mod J; returns (n, found, cost, post-DP steps, modal post-DP index count)"""
    p,r,P=c["p"],c["r"],tuple(c["P"]); rng=random.Random(seed); n=rng.randrange(1,r); Q=mul(n,P,p); M=[]
    NB=NJ//3 if closed else NJ; base=[]
    for _ in range(NB):
        ma,mb=rng.randrange(1,r),rng.randrange(1,r); base.append((ma,mb)); M.append((add(mul(ma,P,p),mul(mb,Q,p),p),ma,mb))
    if closed:
        for i in (1,2):
            mu=pow(c["lam"],i,r)
            for ma,mb in base:
                a_,b_=ma*mu%r,mb*mu%r; M.append((add(mul(a_,P,p),mul(b_,Q,p),p),a_,b_))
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

def jump_stream(r,seed,t,n):
    s=(seed*0xD1B54A32D192ED03 ^ ((t+1)*0x9E3779B97F4A7C15&M64))&M64
    def nxt():
        nonlocal s
        s=(s+0x9E3779B97F4A7C15)&M64; z=s; z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M64; z=((z^(z>>27))*0x94D049BB133111EB)&M64; return z^(z>>31)
    nn=1+nxt()%(r-1)
    return nn,[(1+nxt()%(r-1),1+nxt()%(r-1)) for _ in range(n)]
LAGS=("c1","c2","c3","c4")
def main():
    curves={b:json.load(open(os.path.join(H,"generic%d.json"%b))) for b in SIZES}
    ncert=0
    for cl in curves.values():
        for c in cl: certify(c); ncert+=1
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    cl=D["cell"]; C=D["cols"]; rows={}; pos=0
    for b in SIZES:
        for t in (0,1):
            ce=cl["%d,%d"%(b,t)]; nt=ce["nt"]; db=ce["db"]; L=[]
            for curve in range(20):
                for inst in range(nt):
                    L.append(dict(curve=curve,inst=inst,adds=16*C["a16"][pos],ok=C["ok"][pos],ab=C["ab"][pos]+C["lc"][pos],rs=C["rs"][pos],dps=C["dps"][pos],**{k:C[k][pos] for k in LAGS})); pos+=1
            rows[(b,t)]=L
    assert pos==len(C["a16"])
    out={"ok":True,"curves_certified":ncert,"solves":sum(x["ok"] for L in rows.values() for x in L),"runs":pos}
    # planted n and jump tables regenerated from the splitmix stream; precompute operation recount
    nchk=0
    for b in SIZES:
        pre={0:0,1:0}
        for t in (0,1):
            for x in rows[(b,t)]:
                c=curves[b][x["curve"]]; n,J=jump_stream(c["r"],1000*b+x["curve"]+1,x["inst"],128 if t else 384)
                pre[t]+=sum(pmul_ops(a)+pmul_ops(bb)+1 for a,bb in J)
                if x["inst"]%5==0: assert 0<n<c["r"] and mul(n,tuple(c["P"]),c["p"]) is not None; nchk+=1
            assert pre[t]==cl["%d,%d"%(b,t)]["pre"],(b,t,pre[t],cl["%d,%d"%(b,t)]["pre"])
        out["precompute_ops_per_instance_%d_independent"%b]=round(pre[0]/len(rows[(b,0)]),1); out["precompute_ops_per_instance_%d_closed"%b]=round(pre[1]/len(rows[(b,1)]),1)
    out["planted_n_rechecked"]=nchk; out["precompute_recount_ok"]=True
    for b in SIZES:
        assert [(x["curve"],x["inst"]) for x in rows[(b,0)]]==[(x["curve"],x["inst"]) for x in rows[(b,1)]]
        out["pairs_%d"%b]=len(rows[(b,0)])
        vec={}
        for t in (0,1):
            vec[t]=[]
            for x in rows[(b,t)]:
                sq=math.sqrt(curves[b][x["curve"]]["r"]); cyc=sum(x[k] for k in LAGS)
                vec[t].append([x["adds"]/sq,1-x["ok"],x["c1"],x["c2"],x["c3"],x["c4"],cyc,x["adds"],x["ab"],x["rs"],x["dps"]])
            nm={0:"independent",1:"closed"}[t]
            n_=len(vec[t]); S=[sum(v[q] for v in vec[t]) for q in range(11)]
            out["%d_%s_solved"%(b,nm)]=n_-int(S[1]); out["%d_%s_adds_over_sqrtr"%(b,nm)]=round(S[0]/n_,4)
            out["%d_%s_cycles_per_1e5"%(b,nm)]=round(1e5*S[6]/S[7],2)
            for q,k in enumerate(LAGS): out["%d_%s_%s_per_1e5"%(b,nm,k)]=round(1e5*S[2+q]/S[7],3)
            out["%d_%s_capped_trails_per_1e6"%(b,nm)]=round(1e6*S[8]/S[7],2)
            out["%d_%s_restarts_per_solve"%(b,nm)]=round(S[9]/n_,1); out["%d_%s_dps_per_solve"%(b,nm)]=round(S[10]/n_,1)
        groups={}
        for i,x in enumerate(rows[(b,0)]): groups.setdefault(x["curve"],[]).append(i)
        bs=bootstrap(vec[0],vec[1],groups,zlib.crc32(("bs%d"%b).encode()))
        def stat(f): return [f(s0,s1) for s0,s1 in bs]
        def put(name,pt,vs):
            lo,hi=ci(vs); out["%d_%s"%(b,name)]=round(pt,4); out["%d_%s_lo"%(b,name)]=round(lo,4); out["%d_%s_hi"%(b,name)]=round(hi,4)
        T0=[sum(v[q] for v in vec[0]) for q in range(11)]; T1=[sum(v[q] for v in vec[1]) for q in range(11)]
        put("ratio_adds_closed_over_independent",T1[0]/T0[0],stat(lambda a,c_:c_[0]/a[0]))
        put("ratio_cycles_closed_over_independent",(T1[6]/T1[7])/(T0[6]/T0[7]),stat(lambda a,c_:(c_[6]/c_[7])/(a[6]/a[7])))
        put("ratio_c2_closed_over_independent",(T1[3]/T1[7])/(T0[3]/T0[7]),stat(lambda a,c_:(c_[3]/c_[7])/(a[3]/a[7])))
        put("ratio_capped_closed_over_independent",(T1[8]/T1[7])/(T0[8]/T0[7]),stat(lambda a,c_:(c_[8]/c_[7])/(a[8]/a[7])))
        for t,nm in ((0,"independent"),(1,"closed")):
            for q,k in enumerate(LAGS):
                v=stat((lambda q_,t_:(lambda a,c_:1e5*(a if t_==0 else c_)[2+q_]/(a if t_==0 else c_)[7]))(q,t))
                lo,hi=ci(v); out["%d_%s_%s_per_1e5_lo"%(b,nm,k)]=round(lo,3); out["%d_%s_%s_per_1e5_hi"%(b,nm,k)]=round(hi,3)
            v=stat((lambda t_:(lambda a,c_:1e5*(a if t_==0 else c_)[6]/(a if t_==0 else c_)[7]))(t)); lo,hi=ci(v); out["%d_%s_cycles_per_1e5_lo"%(b,nm)]=round(lo,2); out["%d_%s_cycles_per_1e5_hi"%(b,nm)]=round(hi,2)
            v=stat((lambda t_:(lambda a,c_:(a if t_==0 else c_)[0]/len(vec[0])))(t)); lo,hi=ci(v); out["%d_%s_adds_over_sqrtr_lo"%(b,nm)]=round(lo,4); out["%d_%s_adds_over_sqrtr_hi"%(b,nm)]=round(hi,4)
    # independent pure-Python replay on 24-bit curves
    res={0:[],1:[]}; okp=True
    for ci_,c in enumerate(json.load(open(os.path.join(H,"curves24.json")))):
        certify(c)
        for tt in range(6):
            for t in (0,1):
                n,fd,cost,tot,mx=sim24(c,100*ci_+tt+1,0,closed=t); okp=okp and fd==n; res[t].append(cost/math.sqrt(c["r"]))
    out["py24_solves"]=len(res[0])+len(res[1]); out["py24_all_ok"]=okp
    out["py24_independent_cost"]=round(mean(res[0]),3); out["py24_closed_cost"]=round(mean(res[1]),3)
    out["ok"]=bool(okp)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

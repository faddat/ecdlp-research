#!/usr/bin/env python3
"""Stdlib verifier for T-1596: jump-table size J sweep of the negation-map DP rho (J = 16, 64, 256, 1024), 40, 44 and 48 bits."""
import base64, gzip, json, math, os, random, zlib
H = os.path.dirname(os.path.abspath(__file__)); M64 = (1<<64)-1; RC = 11; SIZES = (40,44,48); JS = (16,64,256,1024); CAPX = 30.0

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
def jump_stream(r,seed,t,n):
    s=(seed*0xD1B54A32D192ED03 ^ ((t+1)*0x9E3779B97F4A7C15&M64))&M64
    def nxt():
        nonlocal s
        s=(s+0x9E3779B97F4A7C15)&M64; z=s; z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M64; z=((z^(z>>27))*0x94D049BB133111EB)&M64; return z^(z>>31)
    nn=1+nxt()%(r-1)
    return nn,[(1+nxt()%(r-1),1+nxt()%(r-1)) for _ in range(n)]
def mean(v): return sum(v)/len(v)
def bootstrap(V,groups,seed,B=1000):
    """cluster bootstrap (curves, then targets within a curve, the same targets for every J): V[J] = list of per-pair vectors; returns per resample a dict J -> column sums"""
    gl=sorted(groups); rng=random.Random(seed); out=[]; nc=len(V[JS[0]][0])
    for _ in range(B):
        s={J:[0.0]*nc for J in JS}
        for _g in gl:
            m=groups[gl[int(rng.random()*len(gl))]]
            for _i in m:
                i=m[int(rng.random()*len(m))]
                for J in JS:
                    v=V[J][i]; sj=s[J]
                    for q in range(nc): sj[q]+=v[q]
        out.append(s)
    return out
def ci(v,B=1000):
    v=sorted(v); return v[int(.025*B)],v[int(.975*B)]
LAGS=("c1","c2","c3","c4")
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
    cl=D["cell"]; C=D["cols"]; rows={}; pos=0
    for b in SIZES:
        for J in JS:
            ce=cl["%d,%d"%(b,J)]; nt=ce["nt"]; L=[]
            for curve in range(20):
                for inst in range(nt):
                    L.append(dict(curve=curve,inst=inst,adds=16*C["a16"][pos],ok=C["ok"][pos],ab=C["ab"][pos]+C["lc"][pos],rs=C["rs"][pos],**{k:C[k][pos] for k in LAGS})); pos+=1
            rows[(b,J)]=L
    assert pos==len(C["a16"])
    out={"ok":True,"curves_certified":ncert,"runs":pos,"solves":sum(x["ok"] for L in rows.values() for x in L)}
    nchk=0
    for b in SIZES:
        for J in JS:
            pre=0
            for x in rows[(b,J)]:
                c=curves[b][x["curve"]]; n,Jt=jump_stream(c["r"],1000*b+x["curve"]+1,x["inst"],J+1)
                pre+=sum(pmul_ops(a)+pmul_ops(bb)+1 for a,bb in Jt)
                if x["inst"]%6==0 and J==256: assert 0<n<c["r"] and mul(n,tuple(c["P"]),c["p"]) is not None; nchk+=1
            assert pre==cl["%d,%d"%(b,J)]["pre"]
            out["precompute_ops_per_instance_%d_J%d"%(b,J)]=round(pre/len(rows[(b,J)]),1)
    out["planted_n_rechecked"]=nchk; out["precompute_recount_ok"]=True
    for b in SIZES:
        keys=[(x["curve"],x["inst"]) for x in rows[(b,256)]]
        for J in JS: assert [(x["curve"],x["inst"]) for x in rows[(b,J)]]==keys
        out["pairs_%d"%b]=len(keys); V={}; groups={}
        for i,x in enumerate(rows[(b,256)]): groups.setdefault(x["curve"],[]).append(i)
        for J in JS:
            V[J]=[]
            for x in rows[(b,J)]:
                sq=math.sqrt(curves[b][x["curve"]]["r"]); V[J].append([x["adds"]/sq,1-x["ok"],x["c1"],x["c2"],x["c3"],x["c4"],x["c1"]+x["c2"]+x["c3"]+x["c4"],x["adds"],x["ab"],x["rs"]])
            n_=len(V[J]); S=[sum(v[q] for v in V[J]) for q in range(10)]; t="%d_J%d"%(b,J)
            out[t+"_solved"]=n_-int(S[1]); out[t+"_censored"]=int(S[1]); out[t+"_adds_over_sqrtr"]=round(S[0]/n_,4)
            out[t+"_cycles_per_1e5"]=round(1e5*S[6]/S[7],2)
            for q,k in enumerate(LAGS): out[t+"_%s_per_1e5"%k]=round(1e5*S[2+q]/S[7],3)
            out[t+"_capped_trails_per_1e6"]=round(1e6*S[8]/S[7],2); out[t+"_restarts_per_solve"]=round(S[9]/n_,1)
        bs=bootstrap(V,groups,zlib.crc32(("bs%d"%b).encode()))
        T={J:[sum(v[q] for v in V[J]) for q in range(10)] for J in JS}
        for J in JS:
            t="%d_J%d"%(b,J)
            v=[s[J][0]/len(V[J]) for s in bs]; lo,hi=ci(v); out[t+"_adds_over_sqrtr_lo"]=round(lo,4); out[t+"_adds_over_sqrtr_hi"]=round(hi,4)
            if J!=256:
                v=[s[J][0]/s[256][0] for s in bs]; lo,hi=ci(v); out[t+"_ratio_vs_256"]=round(T[J][0]/T[256][0],4); out[t+"_ratio_vs_256_lo"]=round(lo,4); out[t+"_ratio_vs_256_hi"]=round(hi,4)
            for q in range(7 if False else 4):
                v=[1e5*s[J][2+q]/s[J][7] for s in bs]; lo,hi=ci(v); out[t+"_%s_per_1e5_lo"%LAGS[q]]=round(lo,3); out[t+"_%s_per_1e5_hi"%LAGS[q]]=round(hi,3)
            v=[1e5*s[J][6]/s[J][7] for s in bs]; lo,hi=ci(v); out[t+"_cycles_per_1e5_lo"]=round(lo,2); out[t+"_cycles_per_1e5_hi"]=round(hi,2)
            v=[1e6*s[J][8]/s[J][7] for s in bs]; lo,hi=ci(v); out[t+"_capped_trails_per_1e6_lo"]=round(lo,2); out[t+"_capped_trails_per_1e6_hi"]=round(hi,2)
        # lag-2 rate times J (flat if the rate scales as 1/J)
        for J in JS: out["%d_J%d_c2_rate_times_J"%(b,J)]=round(1e-5*out["%d_J%d_c2_per_1e5"%(b,J)]*J,4)
    res={}; okp=True
    for ci_,c in enumerate(json.load(open(os.path.join(H,"curves24.json")))[:3]):
        certify(c)
        for J in (8,32,128):
            for tt in range(4):
                n,fd,cost,cyc=sim24(c,100*ci_+tt+1,2,NJ=J); okp=okp and fd==n; res.setdefault(J,[]).append((cost/math.sqrt(c["r"]),cyc))
    out["py24_solves"]=sum(len(v) for v in res.values()); out["py24_all_ok"]=okp
    for J,v in sorted(res.items()): out["py24_J%d_cost"%J]=round(mean([a for a,_ in v]),3); out["py24_J%d_cycle_events"%J]=round(mean([b_ for _,b_ in v]),1)
    out["ok"]=bool(okp)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

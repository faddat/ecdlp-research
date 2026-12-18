#!/usr/bin/env python3
"""Stdlib verifier for T-1653: planted unit-coefficient relations in the jump table of the negation walk, 44 bits."""
import base64, gzip, json, math, os, random, zlib
H = os.path.dirname(os.path.abspath(__file__)); M64 = (1<<64)-1; RC = 11; ARMS = ((64,0),(64,1),(64,8),(128,0),(128,1),(128,8))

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
    gl=sorted(groups); rng=random.Random(seed); out=[]; nc=len(V[ARMS[0]][0])
    for _ in range(B):
        s={J:[0.0]*nc for J in ARMS}
        for _g in gl:
            m=groups[gl[int(rng.random()*len(gl))]]
            for _i in m:
                i=m[int(rng.random()*len(m))]
                for J in ARMS:
                    v=V[J][i]; sj=s[J]
                    for q in range(nc): sj[q]+=v[q]
        out.append(s)
    return out
def ci(v,B=1000):
    v=sorted(v); return v[int(.025*B)],v[int(.975*B)]
LAGS=("c1","c2","c3","c4")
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
def sim24(c,seed,PL,NJ=8,steps=150000):
    """independent pure-Python negation walk (single walker, no DPs, no batch inversion): jump table with PL planted triples a_2 = -(a_0+a_1) at indices 3t..3t+2, random-different-jump escape, history of 12 classes cleared after an escape, counts events by lag 2..12"""
    p,r,P=c["p"],c["r"],tuple(c["P"]); rng=random.Random(seed); M=[]
    for _ in range(NJ): M.append(mul(rng.randrange(1,r),P,p))
    for t in range(PL):
        s=add(M[3*t],M[3*t+1],p); M[3*t+2]=(s[0],(p-s[1])%p)
        assert add(add(M[3*t],M[3*t+1],p),M[3*t+2],p) is None
    X=mul(rng.randrange(1,r),P,p); X=(X[0],min(X[1],p-X[1])); h=[]; ev=[0]*13; esc=False; j0=0
    for _ in range(steps):
        j=(X[0]*2654435761>>7)%NJ
        if esc: j=(j+1+rng.randrange(NJ-1))%NJ; esc=False
        Y=add(X,M[j],p)
        if Y is None: X=mul(rng.randrange(1,r),P,p); X=(X[0],min(X[1],p-X[1])); h=[]; continue
        Y=(Y[0],min(Y[1],p-Y[1])); hit=0
        for g in range(2,13):
            if g-1<=len(h) and h[g-2][0]==Y[0]: hit=g; break
        h=[X]+h[:10]; X=Y
        if hit: ev[hit]+=1; esc=True; h=[]
    return ev
def main():
    curves=json.load(open(os.path.join(H,"curves44.json")))
    ncert=0
    for c in curves: certify(c); ncert+=1
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
    cl=D["cell"]; C=D["cols"]; rows={}; pos=0
    for arm in sorted(ARMS):
        ce=cl["%d,%d"%arm]; nt=ce["nt"]; L=[]
        for curve in range(20):
            for inst in range(nt):
                L.append(dict(curve=curve,inst=inst,adds=16*C["a16"][pos],ok=C["ok"][pos],ab=C["ab"][pos],rs=C["rs"][pos],cyc=[C["cyc"][q][pos] for q in range(12)])); pos+=1
        rows[arm]=L
    assert pos==len(C["a16"])
    out={"ok":True,"curves_certified":ncert,"runs":pos,"solves":sum(x["ok"] for L in rows.values() for x in L)}
    nchk=0; nrel=0
    for arm in ARMS:
        J,PL=arm; pre=0
        for x in rows[arm]:
            c=curves[x["curve"]]; n,Jt=jump_stream(c["r"],1000*44+x["curve"]+1,x["inst"],J)
            r=c["r"]; extra=0
            Jt=list(Jt); base=sum(pmul_ops(a)+pmul_ops(bb)+1 for a,bb in Jt)
            for tr in range(PL):
                a2=(2*r-((Jt[3*tr][0]+Jt[3*tr+1][0])%r))%r; b2=(2*r-((Jt[3*tr][1]+Jt[3*tr+1][1])%r))%r
                assert (Jt[3*tr][0]+Jt[3*tr+1][0]+a2)%r==0 and (Jt[3*tr][1]+Jt[3*tr+1][1]+b2)%r==0
                Jt[3*tr+2]=(a2,b2); extra+=pmul_ops(a2)+pmul_ops(b2)+1
            pre+=base+extra
            if x["inst"]==0 and PL:
                # verify on the curve: the sum of the planted jump points is the identity
                Pt=tuple(c["P"]); Q=mul(n,Pt,c["p"]); p=c["p"]
                for tr in range(PL):
                    pts=[add(mul(a,Pt,p),mul(bb,Q,p),p) for a,bb in Jt[3*tr:3*tr+3]]
                    assert add(add(pts[0],pts[1],p),pts[2],p) is None; nrel+=1
            if x["inst"]%6==0 and arm==(64,0): assert 0<n<r and mul(n,tuple(c["P"]),c["p"]) is not None; nchk+=1
        assert pre==cl["%d,%d"%arm]["pre"],(arm,pre,cl["%d,%d"%arm]["pre"])
    out["planted_n_rechecked"]=nchk; out["planted_triples_verified_on_curve"]=nrel; out["precompute_recount_ok"]=True
    def an(a): return "J%d_%s"%(a[0],{0:"A",1:"B",8:"C"}[a[1]])
    keys=[(x["curve"],x["inst"]) for x in rows[ARMS[0]]]
    for arm in ARMS: assert [(x["curve"],x["inst"]) for x in rows[arm]]==keys
    out["pairs"]=len(keys); groups={}
    for i,k in enumerate(keys): groups.setdefault(k[0],[]).append(i)
    V={}
    for arm in ARMS:
        V[arm]=[]
        for x in rows[arm]:
            sq=math.sqrt(curves[x["curve"]]["r"]); V[arm].append([x["adds"]/sq,1-x["ok"],x["adds"],x["ab"],x["rs"]]+x["cyc"][1:12])   # columns 5..15: lags 2..12
        n_=len(V[arm]); S=[sum(v[q] for v in V[arm]) for q in range(16)]; t=an(arm)
        out[t+"_solved"]=n_-int(S[1]); out[t+"_additions"]=int(S[2]); out[t+"_adds_over_sqrtr"]=round(S[0]/n_,4)
        for g in range(2,13): out[t+"_ev%d"%g]=int(S[3+g])
        out[t+"_rate_lag3_per_addition"]=S[6]/S[2]; out[t+"_cap_restarts"]=int(S[3]); out[t+"_restarts_per_run"]=round(S[4]/n_,1)
    bs=bootstrap(V,groups,zlib.crc32(b"t1653"))
    T={arm:[sum(v[q] for v in V[arm]) for q in range(16)] for arm in ARMS}
    for arm in ARMS:
        t=an(arm); v=[s[arm][0]/len(V[arm]) for s in bs]; lo,hi=ci(v); out[t+"_adds_over_sqrtr_lo"]=round(lo,4); out[t+"_adds_over_sqrtr_hi"]=round(hi,4)
        if arm[1]:
            ref=(arm[0],0); v=[s[arm][0]/s[ref][0] for s in bs]; lo,hi=ci(v); out[t+"_adds_ratio_vs_A"]=round(T[arm][0]/T[ref][0],4); out[t+"_adds_ratio_vs_A_lo"]=round(lo,4); out[t+"_adds_ratio_vs_A_hi"]=round(hi,4)
        v=[1e5*s[arm][6]/s[arm][2] for s in bs]; lo,hi=ci(v); out[t+"_lag3_per_1e5"]=round(1e5*T[arm][6]/T[arm][2],4); out[t+"_lag3_per_1e5_lo"]=round(lo,4); out[t+"_lag3_per_1e5_hi"]=round(hi,4)
        v=[1e5*s[arm][5]/s[arm][2] for s in bs]; lo,hi=ci(v); out[t+"_lag2_per_1e5"]=round(1e5*T[arm][5]/T[arm][2],3); out[t+"_lag2_per_1e5_lo"]=round(lo,3); out[t+"_lag2_per_1e5_hi"]=round(hi,3)
    def ratio(name,f,pt):
        v=[]
        for s in bs:
            try: v.append(f(s))
            except ZeroDivisionError: pass
        lo,hi=ci(v,len(v)); out[name]=round(pt,4); out[name+"_lo"]=round(lo,4); out[name+"_hi"]=round(hi,4)
    r3=lambda T_,arm: T_[arm][6]/T_[arm][2]
    for J in (64,128):
        ratio("lag3_rate_C_over_B_J%d"%J,lambda s:r3(s,(J,8))/r3(s,(J,1)),r3(T,(J,8))/r3(T,(J,1)))
    for pl in (1,8):
        ratio("lag3_rate_J64_over_J128_PL%d"%pl,lambda s:r3(s,(64,pl))/r3(s,(128,pl)),r3(T,(64,pl))/r3(T,(128,pl)))
    # independent replay
    res={}
    for ci_,c in enumerate(json.load(open(os.path.join(H,"curves24.json")))[:3]):
        certify(c)
        for PL in (0,1):
            ev=sim24(c,7+ci_,PL); res.setdefault(PL,[0]*13)
            res[PL]=[a+b for a,b in zip(res[PL],ev)]
    out["py24_lag3_events_PL0"]=res[0][3]; out["py24_lag3_events_PL1"]=res[1][3]; out["py24_lag2_events_PL0"]=res[0][2]; out["py24_lag2_events_PL1"]=res[1][2]
    out["ok"]=bool(res[0][3]==0 and res[1][3]>0)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
if __name__=="__main__": main()

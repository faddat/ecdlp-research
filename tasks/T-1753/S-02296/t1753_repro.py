# T-1753 reproduction: cycle-lag statistics of the negation-canonical r-adding walk.
# Deterministic, stdlib-only, 24-bit certified curve. Per-event state-restoration check.
import math, random, json
M=(1<<64)-1
def splitmix64(x):
    x=(x+0x9e3779b97f4a7c15)&M
    x=((x^(x>>30))*0xbf58476d1ce4e5b9)&M
    x=((x^(x>>27))*0x94d049bb133111eb)&M
    return x^(x>>31)
def is_prime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

# --- certified 24-bit curve (deterministic) ---
rng=random.Random(7401753)
def cornacchia(p):
    gg=2
    while pow(gg,(p-1)//3,p)==1: gg+=1
    w=pow(gg,(p-1)//3,p); r0=(2*w+1)%p
    if r0<p//2+1: r0=p-r0
    a_,bb_=p,r0; lim=math.isqrt(p)
    while bb_>lim: a_,bb_=bb_,a_%bb_
    uu=bb_; rem=p-uu*uu
    assert rem%3==0
    vv=math.isqrt(rem//3); assert uu*uu+3*vv*vv==p
    return uu,vv
def add(A,B,p):
    if A is None: return B
    if B is None: return A
    if A[0]==B[0]:
        if (A[1]+B[1])%p==0: return None
        l=3*A[0]*A[0]*pow(2*A[1],-1,p)%p
    else:
        l=(B[1]-A[1])*pow((B[0]-A[0])%p,-1,p)%p
    x3=(l*l-A[0]-B[0])%p
    return (x3,(l*(A[0]-x3)-A[1])%p)
def mul(k,H,p):
    R=None
    while k:
        if k&1: R=add(R,H,p)
        H=add(H,H,p); k>>=1
    return R
while True:
    p=rng.randrange(int(0.8*2**24),2**24)
    if p%12!=7 or not is_prime(p): continue
    u,v=cornacchia(p)
    cands=[]
    for T in (2*u,-2*u,u+3*v,-(u+3*v),u-3*v,-(u-3*v)):
        N=p+1-T
        if is_prime(N) and N%3==1: cands.append(N)
    if not cands: continue
    r=cands[0]
    b=rng.randrange(1,p)
    x=rng.randrange(1,p); y2=(x*x%p*x+b)%p; y=pow(y2,(p+1)//4,p)
    if y*y%p!=y2: continue
    P=(x,y)
    if mul(r,P,p) is not None: continue
    beta=3
    while pow(beta,(p-1)//3,p)==1 or beta==1: beta+=1
    beta=pow(beta,(p-1)//3,p)
    lam=5
    ok=False
    for cand in (pow(5,(r-1)//3,r), pow(7,(r-1)//3,r)):
        if cand!=1 and mul(cand,P,p)==(beta*P[0]%p,P[1]) and (cand*cand+cand+1)%r==0:
            lam=cand; ok=True; break
    if ok: break
Q=mul(1234567,P,p)
assert mul(r,P,p) is None
print("curve p=%d b=%d r=%d beta=%d lam=%d  ([r]P=inf, [lam]P=(beta x, y) certified)"%(p,b,r,beta,lam))

def run(J, steps, seed):
    JT=[]
    for j in range(J):
        s=splitmix64(seed^(0x4a554d50+j*0x100000001b3))
        aa=1+splitmix64(s)%(r-2); bb=1+splitmix64(s^0xabcdef)%(r-2)
        JT.append(add(mul(aa,P,p),mul(bb,Q,p),p))
    W=64
    def canon(G,a,b):
        x,y=G
        negy=y>p-y
        yc=p-y if negy else y
        sa=(r-a)%r if negy else a
        sb=(r-b)%r if negy else b
        return (x,yc),sa,sb
    def bucket(xc,J):
        return ((xc*0x9E3779B97F4A7C15)&M)*J>>64
    events={L:0 for L in range(1,W+1)}
    n_restore=0; n_scalar=0; lock_breaks=0; consec=0
    a0=1+splitmix64(seed^0x57414c4b)%(r-2); b0=1+splitmix64(seed^0x1234567)%(r-2)
    G=add(mul(a0,P,p),mul(b0,Q,p),p)
    G,a,b=canon(G,a0,b0)
    xc,yc=G
    last={xc:(0,yc,a,b)}
    adds=0
    st_prev=-100
    while adds<steps:
        if consec>=100:
            # deterministic index+1 escape failed: cycle locked; restart walker
            lock_breaks+=1
            a0=1+splitmix64(seed^(0x57414c4b+lock_breaks*0x9e3779b97f4a7c15))%(r-2)
            b0=1+splitmix64(seed^(0x1234567+lock_breaks*0x9e3779b97f4a7c15))%(r-2)
            G=add(mul(a0,P,p),mul(b0,Q,p),p)
            G,a,b=canon(G,a0,b0)
            xc,yc=G
            last={xc:(adds,yc,a,b)}
            consec=0
            continue
        idx=bucket(xc,J)
        G=add(G,JT[idx],p)
        a=(a+JT[idx][0])%r; b=(b+JT[idx][1])%r
        adds+=1
        G,a,b=canon(G,a,b)
        xc,yc=G
        if xc in last:
            st,ly,la,lb=last[xc]
            L=adds-st
            if 1<=L<=W:
                events[L]+=1
                if adds-st_prev<=4: consec+=1
                else: consec=0
                st_prev=adds
                if yc==ly: n_restore+=1        # canonical point restored exactly
                if (la,lb)==(a,b): n_scalar+=1 # full-state cycle (scalars too)
                idx2=idx+1 if idx+1<J else 0   # deterministic escape: index+1
                G=add(G,JT[idx2],p)
                a=(a+JT[idx2][0])%r; b=(b+JT[idx2][1])%r
                adds+=1
                G,a,b=canon(G,a,b)
                xc,yc=G
            else:
                consec=0
        else:
            consec=0
        last[xc]=(adds,yc,a,b)
    return events,n_restore,n_scalar,lock_breaks

STEPS=2500000
SEEDS=(4401753,9901753)
out={}
for J in (64,128):
    tot_ev=0; tot_rst=0; tot_sc=0; tot_rn=0; tot_lck=0; per=[]
    for sd in SEEDS:
        ev,rst,sc,lck=run(J,STEPS,sd)
        tot_ev+=ev[2]; tot_rst+=rst; tot_sc+=sc; tot_lck+=lck
        per.append(dict(seed=sd,lag2=ev[2],lag4=ev[4],lag6=ev[6],lag8=ev[8],
                        odd=sum(ev[L] for L in range(1,W) if L%2==1) if (W:=64) else 0,
                        restored=rst,scalar_eq=sc,lock_breaks=lck,
                        c1=round(ev[2]*2*J/STEPS,4)))
        print("J=%d seed=%d: lags %s lock_breaks=%d"%(J,sd,{str(L):ev[L] for L in sorted(ev) if ev[L]},lck))
    N=STEPS*len(SEEDS)
    c1=tot_ev*2*J/N
    odd_total=sum(p['odd'] for p in per)
    out[J]=dict(steps_per_seed=STEPS,n_seeds=len(SEEDS),lag2_total=tot_ev,
                restored=tot_rst,scalar_eq=tot_sc,odd_events=odd_total,
                c1_pooled=round(c1,4),c1_per_seed=[p['c1'] for p in per],
                lag4_total=sum(p['lag4'] for p in per),
                lag6_total=sum(p['lag6'] for p in per),
                lag8_total=sum(p['lag8'] for p in per),
                organic_lag4_upper95_c2=round(3.69/(N)*2*J*J,4),lock_breaks=tot_lck)
    print("J=%d POOLED: lag2=%d lag4=%d lag6=%d lag8=%d odd=%d c1=%.4f (predict 1); 95%% upper bound on organic c2 = %.4f"%(
        J,tot_ev,out[J]['lag4_total'],out[J]['lag6_total'],out[J]['lag8_total'],odd_total,c1,out[J]['organic_lag4_upper95_c2']))
print("ECDLP_RESULT_JSON:"+json.dumps(out))

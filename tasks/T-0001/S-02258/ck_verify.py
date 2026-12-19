#!/usr/bin/env python3
"""T-0104 / R51.2 follow-up: fold-parity derivation of the negation-map cycle-lag constants c_k.
Deterministic stdlib-only reproduction on a synthetic 24-bit curve.
Walk: canonical (y-folded) negation-canonical rho walk, jump index = (x*K mod J), random jump table.
Counts x-returns at lags 2..8, classifies lag-2 (folds) and lag-4 (folds) classes.
Checks: (1) c_1 = 2J*rate(2) ~= 1 ; (2) c_2 = 2J^2*rate(4) ~= 1/2 ;
        (3) odd-lag returns = 0 ; (4) at every lag-2 return the exponent state (A,B) is EXACTLY restored.
Prints ECDLP_RESULT_JSON as the last line."""
import json, random
from math import sqrt, isqrt

SEED=20241219
J=64
STEPS=400000

def is_prime(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31):
        if n%p==0: return n==p
    d,s=n-1,0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def gen_instance():
    # known-order trick: prime r 24-bit, find prime p = c*r-1 with p%3==2 -> E: y^2=x^3+b has order p+1 = c*r
    rnd=random.Random(SEED)
    while True:
        r=rnd.randrange(2**23,2**24)|1
        if is_prime(r):
            for c in range(2,200):
                p=c*r-1
                if p%3==2 and is_prime(p) and p>3:
                    b=5
                    # point of order r: R = ((p+1)/r)*G where G any curve point; take G=(1, g(1))
                    rhs=(1+b)%p
                    # sqrt mod p via p%3==2 -> cube-root style: use pow(rhs,(2*p-1)//3,p) is a cube root; simpler: pick x until rhs is QR
                    x=2
                    y=None
                    while x<p:
                        rhs=(x*x*x+b)%p
                        if pow(rhs,(p-1)//2,p)==1:
                            y=pow(rhs,(p+1)//4,p)
                            if y*y%p==rhs: break
                        x+=1
                    if y is None or y%p==0: continue
                    G=(x,y)
                    cof=(p+1)//r
                    if cof*r!=p+1: continue
                    R=G
                    for _ in range(cof.bit_length()+2):
                        pass
                    # scalar multiply
                    def add(P,Q):
                        if P is None: return Q
                        if Q is None: return P
                        (x1,y1),(x2,y2)=P,Q
                        if x1==x2 and (y1+y2)%p==0: return None
                        if P==Q: m=(3*x1*x1)*pow(2*y1,-1,p)%p
                        else: m=(y2-y1)*pow(x2-x1,-1,p)%p
                        x3=(m*m-x1-x2)%p
                        return (x3,(m*(x1-x3)-y1)%p)
                    def mul(k,P):
                        Rs=None; d=P
                        while k:
                            if k&1: Rs=add(Rs,d)
                            d=add(d,d); k>>=1
                        return Rs
                    Pp=mul(cof,G)
                    if Pp is None or mul(r,Pp) is not None: continue
                    # target Q = k*P
                    k=rnd.randrange(1,r)
                    Q=mul(k,Pp)
                    if Q is None: continue
                    return dict(p=p,r=r,b=b,P=Pp,Q=Q,k_true=k)

I=gen_instance()
p,r = I['p'], I['r']
Px,Py = I['P']; Qx,Qy = I['Q']
rnd=random.Random(SEED+1)
def hashx(x):
    x^=x>>33; x=(x*0xff51afd7ed55867d)&0xffffffffffffffff; x^=x>>33
    x=(x*0xc4ceb9fe1a85ec53)&0xffffffffffffffff; x^=x>>33; return x
def add(P1,P2):
    if P1 is None: return P2
    if P2 is None: return P1
    x1,y1=P1; x2,y2=P2
    if x1==x2 and (y1+y2)%p==0: return None
    if P1==P2: m=(3*x1*x1)*pow(2*y1,-1,p)%p
    else: m=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(m*m-x1-x2)%p
    return (x3,(m*(x1-x3)-y1)%p)
def mul(kk,P):
    Rs=None; d=P
    while kk:
        if kk&1: Rs=add(Rs,d)
        d=add(d,d); kk>>=1
    return Rs
JT=[]
for i in range(J):
    t=rnd.randrange(1,r)
    q=mul(t,(Px,Py))
    if q is None or q[0]==0: t=(r-1); q=mul(t,(Px,Py))
    JT.append((t,q))
def newstart():
    while True:
        aa=rnd.randrange(1,r); bb=rnd.randrange(1,r)
        A=add((Px,Py) and mul(aa,(Px,Py)), mul(bb,(Qx,Qy)))
        if A is None or A[0]==0: continue
        a_,b_=aa,bb
        if A[1]>p-A[1]: A=(A[0],p-A[1]); a_=(-a_)%r; b_=(-b_)%r
        return (A[0],A[1],a_,b_)
X,Y,AaE,BbE=newstart()
HIST=16
hist=[]
rets=[0]*(HIST+1)
cls2=[0,0]; cls4=[0]*16
seen=set(); degen=0
state_ok=0; state_bad=0
lagodd=0
step=0
while step<STEPS:
    idx=(X*2654435761)%J
    if JT[idx][1][0]==X: idx=(idx+1)%J
    t,(jx,jy)=JT[idx]
    m=(jy-Y)*pow(jx-X,-1,p)%p
    xn=(m*m-X-jx)%p
    yn=(m*(X-xn)-Y)%p
    AaE=(AaE+t)%r
    fold = yn>p-yn
    if fold:
        yn=p-yn; AaE=(-AaE)%r; BbE=(-BbE)%r
    X,Y=xn,yn
    step+=1
    if X==0: continue
    rec=(X,idx,fold,AaE,BbE)
    fr=None
    for d in range(2,HIST+1):
        if len(hist)>=d and hist[-d][0]==X: fr=d; break
    # DP-table analogue: any repeat of a canonical x outside the window breaks
    # locked cycles (engine: exact-state repeat -> degenerate escape)
    if fr is None and X in seen:
        degen+=1
        fr=-1
    seen.add(X)
    hist.append(rec)
    if fr is not None:
        if fr is not None and fr>0 and fr%2==1: lagodd+=1
        rets[fr]+=1
        if fr==2:
            o2=hist[-3]
            if o2[3]==AaE and o2[4]==BbE: state_ok+=1
            else: state_bad+=1
            cls2[0 if hist[-2][2] else 1]+=1
        if fr==4:
            fi=0
            for h in hist[-4:]: fi=(fi<<1)|h[2]
            cls4[fi]+=1
        # escape: one fresh random jump (trajectory-preserving, engine rule)
        # (also taken on degenerate long-cycle repeats: fr==-1)
        while True:
            esc=rnd.randrange(1,r)
            E=mul(esc,(Px,Py))
            if E is None or E[0]==0: continue
            S=add((X,Y),E)
            if S is None or S[0]==0: continue
            na=(AaE+esc)%r
            if S[1]>p-S[1]: S=(S[0],p-S[1]); na=(-na)%r; BbE=(-BbE)%r
            X,Y=S; AaE=na
            break
        hist=[]
c1=rets[2]/step*2*J
c2=rets[4]/step*2*J*J
res=dict(seed=SEED,J=J,steps=step,bits=r.bit_length(),
         rets2=rets[2],rets3=rets[3],rets4=rets[4],rets5=rets[5],rets6=rets[6],rets7=rets[7],rets8=rets[8],
         lag2_folds11=cls2[0],lag2_folds10=cls2[1],
         c1=round(c1,4),c2=round(c2,4),
         lag4_fold_patterns=[i for i in range(16) if cls4[i]],
         state_restored_ok=state_ok,state_restored_bad=state_bad,degen_escapes=degen,
         odd_lag_returns=lagodd)
ok = (abs(c1-1.0)<0.10 and abs(c2-0.5)<0.20 and lagodd==0 and state_bad==0 and cls2[1]==0
      and set(res['lag4_fold_patterns'])<= {0b0101,0b1010})
res['verdict']=bool(ok)
print("ECDLP_RESULT_JSON:"+json.dumps(res))

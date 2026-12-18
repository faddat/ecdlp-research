# Pure-Python reference implementation of the mesh simulation (mirrors mesh.c exactly: xoshiro256** stream, Montgomery-form hashing,
# XY routing, FIFO edge queues, one packet per directed edge per step) used by the verifier to re-simulate a reduced slice.
import math
from collections import deque
M64=(1<<64)-1
def rotl(x,k): return ((x<<k)|(x>>(64-k)))&M64
class Rng:
    def __init__(s,seed): s.seed(seed)
    def seed(s,v):
        s.s=[]
        for _ in range(4):
            v=(v+0x9E3779B97F4A7C15)&M64; z=v
            z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M64; z=((z^(z>>27))*0x94D049BB133111EB)&M64; s.s.append(z^(z>>31))
    def next(s):
        r=(rotl((s.s[1]*5)&M64,7)*9)&M64; t=(s.s[1]<<17)&M64
        s.s[2]^=s.s[0]; s.s[3]^=s.s[1]; s.s[1]^=s.s[2]; s.s[0]^=s.s[3]; s.s[2]^=t; s.s[3]=rotl(s.s[3],45); return r
class Curve:
    def __init__(s,p,a,r): s.p=p;s.a=a;s.r=r
    def add(s,P,Q):
        p=s.p
        if P is None: return Q
        if Q is None: return P
        if P[0]==Q[0]:
            if (P[1]+Q[1])%p==0: return None
            l=(3*P[0]*P[0]+s.a)*pow(2*P[1],-1,p)%p
        else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
        x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
    def mul(s,k,P):
        R=None
        while k:
            if k&1: R=s.add(R,P)
            P=s.add(P,P); k>>=1
        return R
_JT={}
def simulate(inst,PN,DBITS,NJL=12):
    p,a,r=inst['p'],inst['a'],inst['r']; E=Curve(p,a,r); PP=tuple(inst['P']); QQ=tuple(inst['Q']); seed=inst['seed']
    R1=(1<<64)%p
    def mont(x): return x*R1%p
    rng=Rng(seed*7+PN*1000003+12345)
    def rndr(): return rng.next()%r
    save=list(rng.s); NJ=1<<NJL
    if (seed,NJL) not in _JT:
        jr=Rng(seed*13+99); S=[];SA=[];SB=[]
        for j in range(NJ):
            while True:
                sa=jr.next()%r; sb=jr.next()%r; X=E.add(E.mul(sa,PP),E.mul(sb,QQ))
                if X is not None: S.append(X);SA.append(sa);SB.append(sb);break
        _JT[(seed,NJL)]=(S,SA,SB)
    S,SA,SB=_JT[(seed,NJL)]
    rng.s=save
    mask=(1<<DBITS)-1; side=int(math.isqrt(PN))
    R=[None]*PN; WA=[0]*PN; WB=[0]*PN
    for c in range(PN):
        while True:
            aa=rndr(); bb=rndr(); X=E.add(E.mul(aa,PP),E.mul(bb,QQ))
            if X is not None: R[c]=X;WA[c]=aa;WB[c]=bb;break
    edges=[deque() for _ in range(4*PN)]
    tabC={}; tabR={}
    kC=-1;kR=-1;stepC=0;stepR=0;hops=0;maxq=0;npk=0;npkC=0;delivered=0;step=0;doneC=False
    def tryk(a1,b1,a2,b2):
        db=(b1-b2)%r; da=(a2-a1)%r
        if db==0: return -1
        k=da*pow(db,-1,r)%r
        return k if E.mul(k,PP)==QQ else -2
    def deliver(pk):
        nonlocal kR,stepR,delivered
        key=(pk[0],pk[1])
        if key in tabR:
            e=tabR[key]
            if not (e[0]==pk[2] and e[1]==pk[3]) and kR<0:
                k=tryk(e[0],e[1],pk[2],pk[3])
                if k>=0: kR=k; stepR=step
        else: tabR[key]=(pk[2],pk[3])
        delivered+=1
    def route(c,pk):
        nonlocal maxq
        cx=c%side;cy=c//side;dx=pk[4]%side;dy=pk[4]//side
        d=(0 if dx>cx else 1) if cx!=dx else (3 if dy>cy else 2)
        q=edges[c*4+d]; q.append(pk); maxq=max(maxq,len(q))
    while kR<0:
        step+=1
        for c in range(PN):
            X=R[c]; j=((mont(X[0])*0x9E3779B97F4A7C15)&M64)>>(64-NJL)
            Y=E.add(X,S[j])
            if Y is None:
                while True:
                    aa=rndr(); bb=rndr(); Z=E.add(E.mul(aa,PP),E.mul(bb,QQ))
                    if Z is not None: R[c]=Z;WA[c]=aa;WB[c]=bb;break
                continue
            R[c]=Y; WA[c]=(WA[c]+SA[j])%r; WB[c]=(WB[c]+SB[j])%r
            xm=mont(Y[0])
            if (xm&mask)==0:
                if not doneC:
                    key=Y
                    if key in tabC:
                        e=tabC[key]
                        if not (e[0]==WA[c] and e[1]==WB[c]):
                            k=tryk(e[0],e[1],WA[c],WB[c])
                            if k>=0: kC=k;stepC=step;doneC=True
                    else: tabC[key]=(WA[c],WB[c])
                    npkC+=1
                dest=(((xm*0x9E3779B97F4A7C15)&M64)>>32)%PN
                pk=(Y[0],Y[1],WA[c],WB[c],dest); npk+=1
                if dest==c: deliver((pk[0],pk[1],pk[2],pk[3]))
                else: route(c,pk)
        if kR>=0: break
        moved=[]
        for c in range(PN):
            for d in range(4):
                q=edges[c*4+d]
                if q:
                    pk=q.popleft(); cx=c%side;cy=c//side
                    if d==0:cx+=1
                    elif d==1:cx-=1
                    elif d==2:cy-=1
                    else:cy+=1
                    moved.append((pk,cy*side+cx)); hops+=1
        for pk,c in moved:
            if pk[4]==c: deliver(pk)
            else: route(c,pk)
    return dict(stepR=stepR,hops=hops,maxq=maxq,npk=npk,stepC=stepC,kR=kR,kC=kC,npkC=npkC,deliv=delivered)

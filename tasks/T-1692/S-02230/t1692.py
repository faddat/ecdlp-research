#!/usr/bin/env python3
"""T-1692: measured lattice (hexagonal, generators (P,phi(P))) BSGS vs standard BSGS
vs k=3 canonical-folded DP walk. 16/20/24-bit j=0 curves with p=2^k-c pseudo-Mersenne,
p=7 mod 12, prime order N via Cornacchia. Deterministic seeds, stdlib only.
Additions counted at the point-operation level; every n verified by [n]P==Q."""
import math, random, json, sys

def isprime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        ok=False
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: ok=True;break
        if not ok: return False
    return True

def add(A,B,p):
    if A is None: return B
    if B is None: return A
    x1,y1=A; x2,y2=B
    if x1==x2 and (y1+y2)%p==0: return None
    if A==B: lam=3*x1*x1*pow(2*y1,-1,p)%p
    else: lam=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(lam*lam-x1-x2)%p
    return (x3,(lam*(x1-x3)-y1)%p)

class Ctx: pass

def smul(ctx,k,A):
    R=None; Q=A; c=0
    while k:
        if k&1:
            R=add(R,Q,ctx.p); c+=1
        Q=add(Q,Q,ctx.p); c+=1
        k>>=1
    ctx.adds+=c
    return R

def cornacchia3(p):
    g=2
    while pow(g,(p-1)//3,p)==1: g+=1
    r0=(2*pow(g,(p-1)//3,p)+1)%p
    if r0 < p//2+1: r0=p-r0
    a,bb=p,r0
    lim=math.isqrt(p)
    while bb>lim: a,bb=bb,a%bb
    u=bb
    rem=p-u*u
    assert rem%3==0
    v=math.isqrt(rem//3)
    assert u*u+3*v*v==p
    return u,v

def gen_curve(bits,rng):
    k=bits
    c = 9 if k%2==0 else 1
    c -= 12
    while True:
        c += 12
        p=(1<<k)-c
        if p < (1<<(bits-2)): raise RuntimeError("no curve")
        if p%12!=7 or not isprime(p): continue
        try:
            u,v=cornacchia3(p)
        except AssertionError:
            continue
        Tset=[2*u,-2*u,u+3*v,-(u+3*v),u-3*v,-(u-3*v)]
        rng.shuffle(Tset)
        for T in Tset:
            N=p+1-T
            if not isprime(N) or N.bit_length()<bits-3: continue
            g=2
            while pow(g,(p-1)//3,p)==1: g+=1
            beta=pow(g,(p-1)//3,p)
            for _ in range(80):
                bb=rng.randrange(1,p)
                x=rng.randrange(1,p)
                y2=(x*x%p*x+bb)%p
                if pow(y2,(p-1)//2,p)!=1: continue
                y=pow(y2,(p+1)//4,p)
                if y*y%p!=y2: continue
                P=(x,y)
                if mul_free(p,bb,N,P) is None:
                    g2=2
                    while pow(g2,(N-1)//3,N)==1: g2+=1
                    lam=pow(g2,(N-1)//3,N)
                    phiP=(beta*P[0]%p,P[1])
                    if mul_free(p,bb,lam,P)!=phiP:
                        lam=lam*lam%N
                        if mul_free(p,bb,lam,P)!=phiP: continue
                    return p,bb,N,P,beta,lam

def mul_free(p,b,k,A):
    R=None; Q=A
    while k:
        if k&1: R=add(R,Q,p)
        Q=add(Q,Q,p); k>>=1
    return R

def bsgs_standard(ctx,P,Q):
    """standard BSGS. returns (n, memory) or (None, memory). counts additions in ctx."""
    N=ctx.N
    m=math.isqrt(N-1)+1
    W=smul(ctx,m,P)
    tab={}
    cur=None
    for j in range(m):
        if cur is not None: tab.setdefault(cur[0],j)
        if j<m-1: cur=add(cur,P,ctx.p) if cur else P; ctx.adds+=1
    tab.setdefault(P[0],1) if m>=1 else None
    # rebuild cleanly: tab[jP]=j for j=1..m via chain
    tab={}; cur=None; adds=0
    Pt=P
    for j in range(1,m):
        cur=Pt if cur is None else add(cur,P,ctx.p); ctx.adds+=1
        tab.setdefault(cur[0],j)
    mem=len(tab)+1
    Y=Q; base=0
    for i in range(m+1):
        if Y is None:
            n=(i*m)%N
            if mul_free(ctx.p,ctx.b,n,P)==Q: ctx.adds+=adds; return n,mem
            break
        j=tab.get(Y[0])
        if j is not None:
            n=(i*m+j)%N
            if mul_free(ctx.p,ctx.b,n,P)==Q: ctx.adds+=adds; return n,mem
            n2=(n2:=(-n))%N
            if mul_free(ctx.p,ctx.b,n2,P)==Q: return n2,mem
        Y=add(Y,(W[0],(-W[1])%ctx.p),ctx.p); ctx.adds+=1
    return None,mem

def bsgs_lattice(ctx,P,Q,beta,lam):
    """hexagonal-lattice BSGS with generators (P, phi(P)); radius retries close coverage holes."""
    N=ctx.N
    M0=max(2,int(math.ceil(math.sqrt(math.sqrt(N)/3.63))))
    for Mtry in (0,1,2):
        M=M0+Mtry
        phiP=(beta*P[0]%ctx.p,P[1])
        tab={}
        def rowstart(i0,j):
            A=mul_free(ctx.p,ctx.b,i0%N,P) if i0%N else None
            B=mul_free(ctx.p,ctx.b,j%N,phiP) if j%N else None
            return add(A,B,ctx.p)
        cnt=0
        for j in range(-M,M+1):
            disc=4*M*M-3*j*j
            if disc<0: continue
            s=math.isqrt(disc)
            lo=-(-(-j-s)//2); hi=(-j+s)//2
            if hi<lo: continue
            cur=rowstart(lo,j); ctx.adds+=2*int(math.log(max(2,abs(lo)+1))+math.log(max(2,abs(j)+1)))
            for i in range(lo,hi+1):
                if cur is not None: tab.setdefault(cur[0],(i,j)); cnt+=1
                if i<hi: cur=add(cur,P,ctx.p); ctx.adds+=1
        mem=len(tab)
        Y=Q
        for w in ((M,M-1),(M,M+1),(M-1,M),(M+1,M),(M-2,M),(M,M-2)):
            Nw=w[0]*w[0]+w[0]*w[1]+w[1]*w[1]
            W=add(smul(ctx,w[0]%N,P), smul(ctx,w[1]%N,phiP), ctx.p)
            Wi=(W[0],(-W[1])%ctx.p)
            Y2=Y
            for k in range(0,Nw+1):
                if Y2 is None: break
                ij=tab.get(Y2[0])
                if ij is not None:
                    i,j=ij
                    for sgn in (1,-1):
                        n=(sgn*(i+j*lam+k*(w[0]+w[1]*lam)))%N
                        if mul_free(ctx.p,ctx.b,n,P)==Q: return n,mem
                Y2=add(Y2,Wi,ctx.p); ctx.adds+=1
    return None,mem


def folded_walk(ctx,P,Q,beta,lam):
    """k=3 canonical-folded DP Pollard walk (R19-style), per-solve DP table."""
    N=ctx.N
    DB=4; DPMASK=(1<<DB)-1
    NJ=16
    rng=random.Random(ctx.seed)
    jumps=[]
    for _ in range(NJ):
        a=rng.randrange(1,N); b=rng.randrange(0,N)
        pt=add(smul(ctx,a,P),smul(ctx,b,Q),ctx.p)
        jumps.append((a,b,pt))
    def canon(pt):
        if pt is None: return pt
        best=pt[0]; bx=pt[0]
        v=bx
        for _ in range(2):
            v=beta*v%ctx.p
            if v<best: best=v
        return best
    def jump(pt,a,b):
        ix=canon(pt)%NJ
        ja,jb,jp=jumps[ix]
        return add(pt,jp,ctx.p),(a+ja)%N,(b+jb)%N
    cap=int((60.0 if ctx.N<(1<<18) else 20.0)*math.sqrt(N))+1000
    tab={}
    a1=rng.randrange(1,N); b1=rng.randrange(0,N)
    Z=add(smul(ctx,a1,P),smul(ctx,b1,Q),ctx.p)
    adds=0; mem=0
    while adds<cap:
        if Z is not None and (Z[0]&DPMASK)==0:
            key=(canon(Z),0)
            if key in tab:
                pa,pb=tab[key]
                if (pa,pb)!=(a1,b1):
                    d1=(pb-b1)%N; d2=(b1+pb)%N
                    for kk,dd in (((a1-pa)%N,d1),((-(a1+pa))%N,d2)):
                        if dd==0: continue
                        n=kk*pow(dd,N-2,N)%N
                        if mul_free(ctx.p,ctx.b,n,P)==Q: ctx.adds+=adds; return n,mem
                    # escape: rejump
                    Z,a1,b1=jump(Z,a1,b1); adds+=1
                    continue
            else:
                tab[key]=(a1,b1); mem=len(tab)
        Z,a1,b1=jump(Z,a1,b1); adds+=1
    ctx.adds+=adds
    return None,mem

def main():
    rng=random.Random(20261219)
    out={}
    for bits in (16,20,24):
        curves=[]
        made=0
        while made<6:
            try:
                p,bb,N,P,beta,lam=gen_curve(bits,rng)
            except (AssertionError,RuntimeError):
                continue
            curves.append((p,bb,N,P,beta,lam))
            made+=1
        per={"standard":[],"lattice":[],"folded":[]}
        memd={"standard":[],"lattice":[],"folded":[]}
        ninst=0; fails=0
        for rep in range(30):
            (p,bb,N,P,beta,lam)=curves[rep%len(curves)]
            rr=random.Random(90000+rep*77+bits)
            ctx=Ctx(); ctx.p=p; ctx.b=bb; ctx.N=N; ctx.adds=0; ctx.seed=rep*1000+bits
            n=rr.randrange(1,N)
            Q=mul_free(p,bb,n,P)
            sr=math.sqrt(N)
            ctx.adds=0
            ns,mems=bsgs_standard(ctx,P,Q)
            ok1 = ns is not None and mul_free(p,bb,ns,P)==Q
            per["standard"].append(ctx.adds/sr); memd["standard"].append(mems)
            ctx.adds=0
            nl,meml=bsgs_lattice(ctx,P,Q,beta,lam)
            ok2 = nl is not None and mul_free(p,bb,nl,P)==Q
            per["lattice"].append(ctx.adds/sr); memd["lattice"].append(meml)
            ctx.adds=0
            nf,memf=folded_walk(ctx,P,Q,beta,lam)
            ok3 = nf is not None and mul_free(p,bb,nf,P)==Q
            per["folded"].append(ctx.adds/sr); memd["folded"].append(memf)
            ninst+=1
            if not (ok1 and ok2 and ok3): fails+=1
        out[str(bits)]={"per_instance":per,"memory":memd,"n":ninst,"verification_failures":fails}
        print("bits",bits,"done, fails",fails,flush=True)
    json.dump(out,open(sys.argv[1] if len(sys.argv)>1 else "out_t1692.json","w"))
    print("DONE")

if __name__=="__main__":
    main()

#!/usr/bin/env python3
"""Independent Python reference for the same order-6 class walk, written from the specification
rather than from walk.c, used to cross-check the C engine step for step.
The canonical representative is the orbit member whose Montgomery representative x*2^64 mod p is
smallest, which is what the C engine compares; the hash and the DP test use the plain value."""
import sys, json
R = 1 << 64
MASK = R - 1
def splitmix(x):
    x = (x + 0x9E3779B97F4A7C15) & MASK
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK
    return x ^ (x >> 31)
class LCG:
    def __init__(s, seed): s.s = seed & MASK
    def next(s):
        s.s = (s.s * 6364136223846793005 + 1442695040888963407) & MASK
        return splitmix(s.s)
def padd(A,B,p):
    if A is None: return B
    if B is None: return A
    x1,y1=A; x2,y2=B
    if x1==x2:
        if (y1+y2)%p==0: return None
        lam=3*x1*x1%p*pow(2*y1%p,-1,p)%p
    else:
        lam=(y2-y1)%p*pow((x2-x1)%p,-1,p)%p
    x3=(lam*lam-x1-x2)%p
    return (x3,(lam*(x1-x3)-y1)%p)
def pmul(k,A,p):
    Rr=None; Qq=A
    while k:
        if k&1: Rr=padd(Rr,Qq,p)
        Qq=padd(Qq,Qq,p); k>>=1
    return Rr
def canon(pt,p,beta,r,lam,ea,eb):
    x,y=pt
    cands=[(x,0),(beta*x%p,1),(beta*beta%p*x%p,2)]
    best=None
    for xv,a in cands:
        m=xv*R%p
        if best is None or m<best[0]: best=(m,xv,a)
    _,xc,a=best
    s=1; yc=y
    if y>(p-1)//2: yc=(p-y)%p; s=-1
    if a: L=pow(lam,a,r); ea=ea*L%r; eb=eb*L%r
    if s<0: ea=(r-ea)%r; eb=(r-eb)%r
    return (xc,yc),ea,eb
def run(p,b,beta,r,lam,P,Q,J,DB,capmult,seed,maxadds,trace=0):
    rng=LCG(seed)
    jc=[];jd=[];jpt=[]
    for i in range(J):
        c=rng.next()%r; d=rng.next()%r
        jc.append(c); jd.append(d)
        jpt.append(padd(pmul(c,P,p),pmul(d,Q,p),p))
    W=16
    wx=[];wy=[];wa=[];wb=[];hist=[];hn=[];since=[];esc=[]
    for j in range(W):
        a=rng.next()%r; b2=rng.next()%r
        S=padd(pmul(a,P,p),pmul(b2,Q,p),p)
        pt,ea,eb=canon(S,p,beta,r,lam,a,b2)
        wx.append(pt[0]); wy.append(pt[1]); wa.append(ea); wb.append(eb)
        hist.append([0,0,0,0]); hn.append(0); since.append(0); esc.append(0)
    cap=capmult<<DB; dpmask=(1<<DB)-1
    adds=0; dps=0; ev={2:0,3:0,4:0}; capped=0; tr=[]
    dp={}
    while adds<maxadds:
        for j in range(W):
            xo=wx[j]
            h=splitmix(xo ^ 0xA5A5A5A5A5A5A5A5) if esc[j] else splitmix(xo)
            esc[j]=0
            i=h%J
            A=(wx[j],wy[j]); B=jpt[i]
            if A[0]==B[0]:
                a=rng.next()%r; b2=rng.next()%r
                S=padd(pmul(a,P,p),pmul(b2,Q,p),p)
                pt,ea,eb=canon(S,p,beta,r,lam,a,b2)
                wx[j],wy[j],wa[j],wb[j]=pt[0],pt[1],ea,eb
                hn[j]=0; since[j]=0
                continue
            Np=padd(A,B,p); adds+=1
            ea=(wa[j]+jc[i])%r; eb=(wb[j]+jd[i])%r
            pt,ea,eb=canon(Np,p,beta,r,lam,ea,eb)
            wx[j],wy[j],wa[j],wb[j]=pt[0],pt[1],ea,eb
            since[j]+=1
            if j==0 and len(tr)<trace: tr.append(pt[0])
            hit=0
            for L in (2,3,4):
                if hn[j]>=L and hist[j][(hn[j]-L)%4]==pt[0]: hit=L; break
            hist[j][hn[j]%4]=pt[0]; hn[j]+=1
            if hit: ev[hit]+=1; esc[j]=1
            if (pt[0] & dpmask)==0:
                dps+=1
                if pt[0] in dp:
                    a0,b0=dp[pt[0]]
                    if b0!=eb:
                        k=(ea-a0)%r*pow((b0-eb)%r,-1,r)%r
                        return dict(solved=1,k=k,adds=adds,dps=dps,ev2=ev[2],ev3=ev[3],ev4=ev[4],capped=capped,trace=tr)
                else: dp[pt[0]]=(ea,eb)
                since[j]=0
            if since[j]>cap:
                capped+=1
                a=rng.next()%r; b2=rng.next()%r
                S=padd(pmul(a,P,p),pmul(b2,Q,p),p)
                pt2,ea2,eb2=canon(S,p,beta,r,lam,a,b2)
                wx[j],wy[j],wa[j],wb[j]=pt2[0],pt2[1],ea2,eb2
                hn[j]=0; since[j]=0
    return dict(solved=0,k=0,adds=adds,dps=dps,ev2=ev[2],ev3=ev[3],ev4=ev[4],capped=capped,trace=tr)

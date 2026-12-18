#!/usr/bin/env python3
"""Build exact Semaev S3/S4 for y^2=x^3+a x+b: 6-variable integer polynomial. (T-1271)"""
NV=6
def add(P,Q,c=1):
    R=dict(P)
    for m,v in Q.items():
        R[m]=R.get(m,0)+c*v
        if R[m]==0: del R[m]
    return R
def mul(P,Q):
    R={}
    for m,v in P.items():
        for n,w in Q.items():
            k=tuple(i+j for i,j in zip(m,n)); R[k]=R.get(k,0)+v*w
    return {k:v for k,v in R.items() if v}
def sc(P,c): return {m:c*v for m,v in P.items()} if c else {}
def var(i):
    m=[0]*NV; m[i]=1; return {tuple(m):1}
V=[var(i) for i in range(NV)]; A,B=V[4],V[5]
def S3coef(u,v):
    d=add(u,v,-1); c2=mul(d,d); s=add(u,v); p=mul(u,v)
    c1=sc(add(mul(s,add(p,A)),sc(B,2)),-2); q=add(p,A,-1)
    c0=add(mul(q,q),sc(mul(B,s),4),-1); return c2,c1,c0
def S4():
    a_,b_,c_=S3coef(V[0],V[1]); d_,e_,f_=S3coef(V[2],V[3])
    t1=add(mul(a_,f_),mul(c_,d_),-1); t2=add(mul(a_,e_),mul(b_,d_),-1); t3=add(mul(b_,f_),mul(c_,e_),-1)
    return add(mul(t1,t1),mul(t2,t3),-1)
def stats(P): return {"monomials":len(P),"total_deg":max(sum(m[:4]) for m in P),"per_var":[max(m[i] for m in P) for i in range(4)]}

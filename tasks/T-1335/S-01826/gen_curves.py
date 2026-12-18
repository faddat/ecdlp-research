import json, math, random
import numpy as np
from math import isqrt
def isprime(n):
    if n<2: return False
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%a==0: return n==a
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def add(P,Q,a,p):
    if P is None:return Q
    if Q is None:return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0:return None
        l=(3*P[0]**2+a)*pow(2*P[1],-1,p)%p
    else:l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p;return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,a,p):
    R=None
    while k:
        if k&1:R=add(R,P,a,p)
        P=add(P,P,a,p);k>>=1
    return R
def sqrtmod(a,p):
    a%=p
    if a==0:return 0
    if pow(a,(p-1)//2,p)!=1:return None
    if p%4==3:return pow(a,(p+1)//4,p)
    q=p-1;s=0
    while q%2==0:q//=2;s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1:z+=1
    c=pow(z,q,p);x=pow(a,(q+1)//2,p);t=pow(a,q,p);m=s
    while t!=1:
        i=0;tt=t
        while tt!=1:tt=tt*tt%p;i+=1
        b=pow(c,1<<(m-i-1),p);x=x*b%p;c=b*b%p;t=t*c%p;m=i
    return x
def randpt(a,b,p,rng):
    while True:
        x=rng.randrange(p);y=sqrtmod(x**3+a*x+b,p)
        if y is not None:return (x,y)
def j0(bits,rng):
    while True:
        p=rng.randrange(1<<(bits-1),1<<bits)|1
        if p%3!=1 or not isprime(p):continue
        # 4p=u^2+3v^2 by brute over v
        sol=None
        for v in range(1,isqrt(4*p//3)+1):
            u2=4*p-3*v*v;u=isqrt(u2)
            if u*u==u2: sol=(u,v);break
        if not sol:continue
        u,v=sol
        for t in {u,-u,(u+3*v)//2,-(u+3*v)//2,(u-3*v)//2,-(u-3*v)//2}:
            r=p+1-t
            if not isprime(r) or r==p: continue
            for b in range(1,60):
                P=randpt(0,b,p,rng)
                if mul(r,P,0,p) is None and mul(1,P,0,p) is not None:
                    return {"kind":"j0","bits":bits,"p":p,"A":0,"B":b,"r":r,"P":list(P)}
def general(bits,rng):
    while True:
        p=rng.randrange(1<<(bits-1),1<<bits)|1
        if not isprime(p) or p%3==2 and False:continue
        sq=np.zeros(p,dtype=np.bool_); xs=np.arange(p,dtype=np.int64); sq[(xs*xs)%p]=True
        for _ in range(40):
            A=rng.randrange(1,p);B=rng.randrange(1,p)
            if (4*pow(A,3,p)+27*B*B)%p==0:continue
            f=(((xs*xs%p)*xs%p)+A*xs+B)%p
            qr=sq[f]&(f!=0); cnt=int(qr.sum())*2+int((f==0).sum())+1
            if isprime(cnt) and cnt!=p:
                P=randpt(A,B,p,rng)
                if mul(cnt,P,A,p) is None: return {"kind":"general","bits":bits,"p":p,"A":A,"B":B,"r":cnt,"P":list(P)}
rng=random.Random(11); out=[]
for bits in (20,22,24): out.append(general(bits,rng)); print(out[-1],flush=True)
for bits in (28,32,36,40): out.append(j0(bits,rng)); print(out[-1],flush=True)
json.dump(out,open("curves.json","w"))

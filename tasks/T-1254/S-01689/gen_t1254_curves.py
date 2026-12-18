#!/usr/bin/env python3
"""Find b giving a selected prime order N on a p=2^k-c j=0 curve and list 10 b-values."""
import math, json, random, sys

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a%n==0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def sqrt_mod(a,p):
    a%=p
    if a==0: return 0
    if pow(a,(p-1)//2,p)!=1: return None
    if p%4==3: return pow(a,(p+1)//4,p)
    q,s=p-1,0
    while q%2==0: q//=2; s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1: z+=1
    m,c,t,r=s,pow(z,q,p),pow(a,q,p),pow(a,(q+1)//2,p)
    while t!=1:
        i,t2=0,t
        while t2!=1: t2=t2*t2%p; i+=1
        b=pow(c,1<<(m-i-1),p)
        m,c,t,r=i,b*b%p,t*b*b%p,r*b%p
    return r

def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0:return None
        l=3*x1*x1*pow(2*y1,-1,p)%p
    else:l=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(l*l-x1-x2)%p; return x3,(l*(x1-x3)-y1)%p

def mul(k,P,p):
    R=None
    while k:
        if k&1:R=add(R,P,p)
        P=add(P,P,p);k>>=1
    return R

def find_b(p,N,seed=1):
    rng=random.Random(seed)
    for attempt in range(10000):
        b=(rng.randrange(1,p) if attempt else 1)
        for x in range(0,30):
            rhs=(x*x*x+b)%p
            y=sqrt_mod(rhs,p)
            if y is None: continue
            if y==0 or x==0 and y==0: continue
            P=(x,y)
            if mul(N,P,p) is None:
                return b,P,attempt
    return None

if __name__=='__main__':
    # selected from scan: (k,c,p,L,M,N)
    sel={24:[(3,16777213,16770451),(63,16777153,16774759),(75,16777141,16776211),(249,16776967,16783579),(255,16776961,16782001)],
         28:[(309,268435147,268402669),(495,268434961,268439803),(507,268434949,268467211),(669,268434787,268436797),(753,268434703,268419667)],
         32:[(315,4294966981,4294939651),(705,4294966591,4295002441),(1059,4294966237,4295090263),(1065,4294966231,4295030881),(1119,4294966177,4294835173)]}
    out={}
    for k,rows in sel.items():
        out[str(k)]=[]
        for c,p,N in rows:
            fb=find_b(p,N,seed=1000*k+len(out[str(k)]))
            if fb is None: print('NO B',k,p,N); continue
            b0,P0,att=fb
            print(k,p,N,'b',b0,'P',P0,'attempts',att)
            out[str(k)].append({'k':k,'c':c,'p':p,'r':N,'b0':b0,'P0':P0})
    json.dump(out,open('t1254_curve_seeds.json','w'))

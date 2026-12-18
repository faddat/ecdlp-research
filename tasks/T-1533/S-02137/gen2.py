#!/usr/bin/env python3
import random, sys, json

def isprime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def nextprime(n):
    n|=1
    while not isprime(n): n+=2
    return n

def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    if P==Q: m=(3*x1*x1)*pow(2*y1,-1,p)%p
    else: m=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(m*m-x1-x2)%p
    return (x3,(m*(x1-x3)-y1)%p)

def mul(k,P,p):
    R=None; A=P
    while k:
        if k&1: R=add(R,A,p)
        A=add(A,A,p); k>>=1
    return R

def gen(bits,count,seed0):
    count=min(count,24)
    out=[]
    for i in range(count):
        rng=random.Random(seed0+i)
        while True:
            r=nextprime(rng.getrandbits(bits-1)|(1<<(bits-1)))
            if r.bit_length()!=bits: continue
            p=None
            for c in range(12,720,12):  # need c*r == 0 mod 3 and c*r-1 == 3 mod 4 (c multiple of 12)
                q=c*r-1
                if q%3==2 and isprime(q): p=q; break
            if p is None: continue
            b=rng.randrange(2,p)
            while True:
                x=rng.randrange(1,p)
                rhs=(x*x%p*x+b)%p
                y=pow(rhs,(p+1)//4,p)
                if y*y%p==rhs: break
            C=mul(c,(x,y),p)
            if C is None or C[0]==0: continue
            P=C
            if mul(r,P,p) is not None: continue
            k=rng.randrange(1,r)
            Q=mul(k,P,p)
            if Q is None: continue
            out.append(dict(bits=bits,i=i,p=p,b=b,r=r,c=c,Px=P[0],Py=P[1],Qx=Q[0],Qy=Q[1],k=k))
            break
        print("inst",bits,i,flush=True)
    return out

if __name__=='__main__':
    bits=int(sys.argv[1]); res=gen(bits,50,4100+(bits-40)*1000)
    json.dump(res,open(sys.argv[2],'w'))
    print("done",bits,len(res))

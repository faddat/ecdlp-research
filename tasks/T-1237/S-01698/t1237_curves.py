#!/usr/bin/env python3
"""Generate one certified prime-order 24/28/32-bit E:y^2=x^3+b (j=0) curve per size."""
import math, random, json, time

def is_prime(n):
    if n < 2: return False
    small=(2,3,5,7,11,13,17,19,23,29,31,37)
    for p in small:
        if n%p==0:return n==p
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

class Curve:
    def __init__(self,p,a,b):self.p=p;self.a=a;self.b=b
    def add(self,P,Q):
        if P is None:return Q
        if Q is None:return P
        p=self.p;x1,y1=P;x2,y2=Q
        if x1==x2:
            if (y1+y2)%p==0:return None
            lam=(3*x1*x1+self.a)*pow(2*y1,-1,p)%p
        else:lam=(y2-y1)*pow((x2-x1)%p,-1,p)%p
        x3=(lam*lam-x1-x2)%p
        return (x3,(lam*(x1-x3)-y1)%p)
    def neg(self,P):return None if P is None else (P[0],(-P[1])%self.p)
    def mul(self,k,P):
        if k<0:k=-k;P=self.neg(P)
        R=None
        while k:
            if k&1:R=self.add(R,P)
            P=self.add(P,P);k>>=1
        return R
    def rand_point(self,rng):
        p=self.p
        while True:
            x=rng.randrange(p)
            rhs=(x*x*x+self.a*x+self.b)%p
            y=pow(rhs,(p+1)//4,p)
            if y*y%p==rhs:return (x,y)
    def order(self,rng):
        p=self.p; w=int(2*math.isqrt(p))+3; s=math.isqrt(w)+1; S=2*s+1
        for _ in range(8):
            R=self.rand_point(rng)
            baby={None:0};pos=None
            for j in range(1,s+1):
                pos=self.add(pos,R);baby[pos]=j;baby[self.neg(pos)]=-j
            T=self.mul(p+1,R); X=self.neg(T)
            SR=self.mul(S,R);gneg=self.neg(SR)
            cands=set();Y=X
            for g in range(0,w//S+2):
                if Y in baby:
                    i=g*S+baby[Y]
                    if abs(i)<=w:cands.add(i)
                Y=self.add(Y,gneg)
            Y=self.add(X,SR)
            for g in range(1,w//S+2):
                if Y in baby:
                    i=-g*S+baby[Y]
                    if abs(i)<=w:cands.add(i)
                Y=self.add(Y,SR)
            if len(cands)==1:
                return p+1+next(iter(cands))
        return None

def make_curve(bits,rng):
    while True:
        p=rng.randrange(1<<(bits-1),1<<bits)|1
        p-=(p-7)%12
        if p.bit_length()!=bits or not is_prime(p):continue
        for _ in range(80):
            b=rng.randrange(1,p)
            E=Curve(p,0,b)
            N=E.order(rng)
            if N is None or N==p or not is_prime(N) or N<1000:continue
            P=E.rand_point(rng)
            if E.mul(N,P) is not None:continue
            return E,P,N

def main():
    out={}
    for bits in (24,28,32):
        t=time.time();rng=random.Random(31037+bits)
        E,P,r=make_curve(bits,rng)
        out[str(bits)]={'bits':bits,'p':E.p,'a':E.a,'b':E.b,'r':r,'P':list(P)}
        print(bits,'p',E.p,'r',r,'P',P,'sec',round(time.time()-t,2),flush=True)
    json.dump(out,open('ecdlp/t1237_curves.json','w'),indent=2)

if __name__=='__main__': main()

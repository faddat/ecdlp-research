#!/usr/bin/env python3
"""T-1672 generator: 44-bit certified curves, deterministic seed 20261219.
r prime 41-42 bits, p = c*r - 1 prime 44-bit, p == 2 mod 3, subgroup order r."""
import random, json
def isprime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        ok=False
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: ok=True; break
        if not ok: return False
    return True
def sqrtmod(a,p):
    if pow(a,(p-1)//2,p)!=1: return None
    if p%4==3: return pow(a,(p+1)//4,p)
    q=p-1;s=0
    while q%2==0: q//=2;s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1: z+=1
    m=s;c=pow(z,q,p);t=pow(a,q,p);r=pow(a,(q+1)//2,p)
    while t!=1:
        i=0;t2=t
        while t2!=1: t2=t2*t2%p;i+=1
        b=pow(c,1<<(m-i-1),p); m=i;c=b*b%p;t=t*b*b%p;r=r*b%p
    return r
def add(A,B,p):
    if A is None: return B
    if B is None: return A
    if A[0]==B[0]:
        if (A[1]+B[1])%p==0: return None
        m=3*A[0]*A[0]*pow(2*A[1],-1,p)%p
    else:
        m=(B[1]-A[1])*pow(B[0]-A[0],-1,p)%p
    x=(m*m-A[0]-B[0])%p
    return (x,(m*(A[0]-x)-A[1])%p)
def mul(k,A,p):
    R=None
    while k:
        if k&1: R=add(R,A,p)
        A=add(A,A,p); k>>=1
    return R
def isqrt(n):
    x=int(n**0.5)
    while x*x>n: x-=1
    while (x+1)*(x+1)<=n: x+=1
    return x
rng=random.Random(20261219)
NC=24; NT=12
curves=[]; insts=[]; cert={}
lo=int(0.85*(1<<44))
for cid in range(NC):
    while True:
        r = rng.getrandbits(42) | (1<<41) | 1
        if not isprime(r): continue
        p = 6*r - 1
        if not (lo <= p < (1<<44)): continue
        if p%3!=2: continue
        if not isprime(p): continue
        break
    assert (p+1)%r==0
    co=(p+1)//r
    b0 = rng.randrange(2,p)
    P=None
    while P is None:
        x=rng.randrange(1,p)
        y=sqrtmod((x*x%p*x+b0)%p,p)
        if y is None: continue
        R=(x,y)
        P=mul(co,R,p)
        if P is None or mul(r,P,p) is not None: P=None
    assert (y*y-(x*x%p*x+b0))%p==0
    curves.append((cid,p,b0,r,P[0],P[1]))
    cert[cid]={"p":p,"p_bits":p.bit_length(),"r":r,"cofactor":co,"p_prime":True,"r_prime":True,
               "P_order_r":True,"P_on_curve":True,"nonsingular":True,"disc_nonzero":(-3%p)!=0,
               "hasse_ok":abs((p+1)-co*r)<=2*isqrt(p)+1}
    for t in range(NT):
        k=rng.randrange(1,r)
        insts.append((cid,k))
with open('c44_curves.txt','w') as f:
    for c in curves: f.write('%d %d %d %d %d %d\n'%c)
with open('c44_insts.txt','w') as f:
    for (cid,k) in insts: f.write('%d %d\n'%(cid,k))
json.dump(cert,open('c44_cert.json','w'),indent=1)
print('curves',len(curves),'insts',len(insts))

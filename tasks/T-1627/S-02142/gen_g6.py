#!/usr/bin/env python3
"""T-1627 instance generator (own implementation, seed 20261219).
Prime-order j=0 curves y^2 = x^3 + b over F_p with p = 7 mod 12:
- random p in [0.8*2^bits, 2^bits), p prime, p = 7 mod 12
- Cornacchia: p = u^2 + 3*v^2; sextic-twist traces T in {+/-2u, +/-(u+3v), +/-(u-3v)}
- N = p+1-T prime  =>  #E(F_p) = N for suitable b (verified by [N]P = O)
- beta = primitive cube root of unity mod p; lambda = primitive cube root mod N
  with [lambda]P = (beta*x, y)  (order-3 endomorphism eigenvalue on the group)
- lambda exists because the order-3 endomorphism acts nontrivially on E(F_p), 3 | N-1.
Sizes 44/48/52: 20 curves x 10 targets = 200 paired instances per size (600 total).
curves.txt: "id p b0 r Px Py beta lam"; inst.txt: "curve_id k" (Q=[k]P recomputed on load).
"""
import random, math

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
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

def cornacchia3(p):
    # p = u^2 + 3 v^2 for prime p = 1 mod 3, via sqrt(-3) mod p and Euclid
    g=2
    while pow(g,(p-1)//3,p)==1: g+=1
    r0=(2*pow(g,(p-1)//3,p)+1)%p   # sqrt(-3) mod p
    if r0 < p//2+1: r0=p-r0
    a,b=p,r0
    lim=math.isqrt(p)
    while b>lim: a,b=b,a%b
    u=b
    rem=p-u*u
    assert rem%3==0
    v=math.isqrt(rem//3)
    assert u*u+3*v*v==p
    return u,v

def cube_root_unity(m,rng):
    while True:
        g=rng.randrange(2,m); w=pow(g,(m-1)//3,m)
        if w!=1 and (w*w+1)%m!=0: return w

def gen_curve(bits,rng):
    while True:
        p=rng.randrange(int(0.8*(1<<bits)),1<<bits)
        if p%12!=7 or not isprime(p): continue
        u,v=cornacchia3(p)
        Tset={2*u,-2*u,u+3*v,-(u+3*v),u-3*v,-(u-3*v)}
        for T in Tset:
            N=p+1-T
            if not isprime(N): continue
            for _ in range(50):
                b=rng.randrange(1,p)
                x=rng.randrange(1,p)
                y2=(x*x%p*x+b)%p
                y=pow(y2,(p+1)//4,p)
                if y*y%p!=y2: continue
                P=(x,y)
                if mul(N,P,p) is None:
                    return p,b,N,P
    # unreachable
rng=random.Random(20261219)
out_c=[]; out_i=[]; cid=0
for bits in (44,48,52):
    made=0
    while made<20:
        p,b,r,P=gen_curve(bits,rng)
        beta=cube_root_unity(p,rng)
        lam=cube_root_unity(r,rng)
        if mul(lam,P,p)!=(beta*P[0]%p,P[1]):
            lam=lam*lam%r
        assert mul(lam,P,p)==(beta*P[0]%p,P[1]) and (lam*lam+lam+1)%r==0
        out_c.append("%d %d %d %d %d %d %d %d"%(cid,p,b,r,P[0],P[1],beta,lam))
        for t in range(10):
            k=rng.randrange(1,r)
            out_i.append("%d %d"%(cid,k))
        made+=1; cid+=1
open("g6_curves.txt","w").write("\n".join(out_c)+"\n")
open("g6_inst.txt","w").write("\n".join(out_i)+"\n")
print("curves",cid,"instances",len(out_i))

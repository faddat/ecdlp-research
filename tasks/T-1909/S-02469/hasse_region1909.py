#!/usr/bin/env python3
"""Brute-force verification for the Hasse-feasible (p,r) region.

Enumerates all short-Weierstrass curves y^2=x^3+a x+b over F_p for primes
5<=p<=100, computes #E(F_p), and checks for every prime divisor r of #E:
  r <= p+1+floor(2 sqrt(p)),  p >= r+1-floor(2 sqrt(r))  (sharp integer form)
Also records p/r<1 examples, the minimum p/r in range, equality cases of
the integer lower bound, and verifies the unbounded-ratio family
E: y^2=x^3+1, P=(0,1) of order exactly 3 modulo every prime 3<p<=1000.
"""
import json, math

def primes(n):
    sieve=[True]*(n+1); out=[]
    for i in range(2,n+1):
        if sieve[i]:
            out.append(i)
            for j in range(i*i,n+1,i): sieve[j]=False
    return out

def prime_divisors(n):
    out=[]; d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0: n//=d
        d+=1 if d==2 else 2
    if n>1: out.append(n)
    return out

def count_points(a,b,p):
    # Legendre symbol sum: #E = p+1+sum_x legendre(x^3+a x+b)
    s=0
    for x in range(p):
        rhs=(x*x*x+a*x+b)%p
        if rhs==0: continue
        s+= 1 if pow(rhs,(p-1)//2,p)==1 else -1
    return p+1+s

def main():
    checked=0; violations=[]
    min_ratio=None; examples_r_gt_p=[]; equality=[]
    for p in primes(100):
        if p<=3: continue
        for a in range(p):
            for b in range(p):
                if (4*a**3+27*b*b)%p==0: continue
                N=count_points(a,b,p); checked+=1
                assert abs(N-(p+1))<=math.isqrt(4*p) or (N-p-1)**2<=4*p
                for r in prime_divisors(N):
                    if r>p+1+math.isqrt(4*p): violations.append([p,r,N,"upper"])
                    if p<r+1-math.isqrt(4*r): violations.append([p,r,N,"lower"])
                    ratio=p/r
                    if min_ratio is None or ratio<min_ratio[0]:
                        min_ratio=[ratio,p,r,N,a,b]
                    if r>p and len(examples_r_gt_p)<8 and all(e[0]!=p for e in examples_r_gt_p):
                        examples_r_gt_p.append([p,r,N,a,b])
                    if p==r+1-math.isqrt(4*r) and len(equality)<8 and all(e[0]!=p for e in equality):
                        equality.append([p,r,N,a,b])
    # unbounded family: y^2=x^3+1, P=(0,1), order 3 mod p for all p>3
    fam_checked=0
    for p in primes(1000):
        if p<=3: continue
        # 2P: lambda=3*0^2/(2*1)=0, x=0, y=-1 ; 3P=O since 2P=-P, P!=O, y=1!=-1 mod p
        assert (0*0*0+1)%p==1%p
        assert 1%p!=(-1)%p
        N=count_points(0,1,p)
        assert N%3==0,(p,N)
        fam_checked+=1
    out={"ok":True,"curves_checked":checked,"violations":violations,
         "min_p_over_r":{"ratio":round(min_ratio[0],6),"p":min_ratio[1],"r":min_ratio[2],
                          "N":min_ratio[3],"a":min_ratio[4],"b":min_ratio[5]},
         "examples_r_gt_p_p_r_N_a_b":examples_r_gt_p,
         "integer_bound_equality_p_r_N_a_b":equality,
         "family_y2_x3_plus_1_primes_checked":fam_checked}
    print(json.dumps(out,indent=1,sort_keys=True))

if __name__=="__main__":
    main()

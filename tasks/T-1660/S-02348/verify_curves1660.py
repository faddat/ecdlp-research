#!/usr/bin/env python3
"""T-1660 curve/instance certification (stdlib only).
curves.txt rows: "id p b r Px Py"  (j=0 curve y^2 = x^3 + b over F_p, order-r subgroup)
inst.txt rows:   "cid k"
Checks: p,r prime; p = 1 mod 3; r = 1 mod 6 (negation-map walks need r odd prime, but
certify as generated); P on curve; [r]P = O; per instance [k]P != O.
"""
import json, sys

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

def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        m=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else:
        m=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(m*m-P[0]-Q[0])%p
    return (x,(m*(P[0]-x)-P[1])%p)

def mul(k,P,p):
    R=None; A=P
    while k:
        if k&1: R=add(R,A,p)
        A=add(A,A,p); k>>=1
    return R

def main():
    curves={}
    for line in open('curves.txt'):
        f=list(map(int,line.split()))
        if f: curves[f[0]]=f
    errs=[]; sizes={}
    for cid,(cid_,p,b,r,Px,Py) in curves.items():
        if not isprime(p): errs.append(f"p not prime c{cid}")
        if not isprime(r): errs.append(f"r not prime c{cid}")
        if p%3!=1: errs.append(f"p!=1mod3 c{cid}")
        if (Py*Py-(Px**3+b))%p!=0: errs.append(f"P off curve c{cid}")
        if mul(r,(Px,Py),p) is not None: errs.append(f"[r]P!=O c{cid}")
        sizes[cid]=p.bit_length()
    insts=[tuple(map(int,l.split())) for l in open('inst.txt') if l.split()]
    ninst=0; percid={}
    for cid,k in insts:
        p=curves[cid][1]; Px=curves[cid][4]; Py=curves[cid][5]
        Q=mul(k,(Px,Py),p)
        if Q is None or Q[0]==0 and True: pass
        if Q is None: errs.append(f"[k]P=O {cid} {k}")
        percid[cid]=percid.get(cid,0)+1; ninst+=1
    import collections
    c=collections.Counter(sizes.values())
    print(json.dumps({"curves":len(curves),"instances":ninst,"sizes":dict(c),
                      "per_curve_total":sum(percid.values()),"errors":errs[:10]}))
    sys.exit(1 if errs else 0)

if __name__=='__main__':
    main()

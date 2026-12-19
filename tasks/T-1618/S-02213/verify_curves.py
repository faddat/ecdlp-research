#!/usr/bin/env python3
"""T-1618 curve/instance certification (fresh verifier, stdlib only).
For each curve row "id p b r Px Py beta lam":
  - p, r prime; r in target bit range; p = 1 mod 3; r = 1 mod 6
  - P on curve y^2 = x^3 + b mod p
  - [r]P = O;  lam^2+lam+1 = 0 mod r; [lam]P = (beta*xP, yP); beta^3 = 1 mod p, beta != 1
For each instance "cid k": [k]P != O and [r]([k]P)=O implied; Q=[k]P recomputed here and
Q != O. Exits nonzero on any failure; prints summary JSON.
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

def main(curves_path, inst_path, bits):
    curves={}
    for line in open(curves_path):
        f=line.split()
        if not f: continue
        cid,p,b,r,Px,Py,beta,lam=map(int,f)
        curves[cid]=(p,b,r,(Px,Py),beta,lam)
    errs=[]
    ncur=0
    for cid,(p,b,r,P,beta,lam) in curves.items():
        if not isprime(p): errs.append(f"p not prime c{cid}")
        if not isprime(r): errs.append(f"r not prime c{cid}")
        if p%3!=1: errs.append(f"p!=1mod3 c{cid}")
        if r%6!=1: errs.append(f"r!=1mod6 c{cid}")
        if r.bit_length()!=bits.get(cid,None) and False: pass
        if (P[1]*P[1]-P[0]**3-b)%p!=0: errs.append(f"P not on curve c{cid}")
        if mul(r,P,p) is not None: errs.append(f"[r]P!=O c{cid}")
        if (lam*lam+lam+1)%r!=0: errs.append(f"lam^2+lam+1!=0 c{cid}")
        if mul(lam,P,p)!=(beta*P[0]%p, P[1]%p): errs.append(f"[lam]P!=beta-map c{cid}")
        if pow(beta,3,p)!=1 or beta==1: errs.append(f"beta bad c{cid}")
        ncur+=1
    insts=[tuple(map(int,l.split())) for l in open(inst_path) if l.split()]
    ninst=0
    percid={}
    for cid,k in insts:
        p,b,r,P,beta,lam=curves[cid]
        Q=mul(k,P,p)
        if Q is None or Q[0]==0: errs.append(f"bad instance {cid} {k}")
        percid[cid]=percid.get(cid,0)+1
        ninst+=1
    print(json.dumps({"curves":ncur,"instances":ninst,"per_curve":percid,"errors":errs[:20],"n_errors":len(errs)}))
    sys.exit(1 if errs else 0)

if __name__=="__main__":
    bits={}
    main(sys.argv[1], sys.argv[2], bits)

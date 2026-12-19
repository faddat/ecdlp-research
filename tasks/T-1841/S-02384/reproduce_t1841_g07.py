#!/usr/bin/env python3
"""reproduce_t1841_g07.py - deterministic stdlib verifier for the T-1841 A=2 contrast.
Decodes the shipped per-mode result files, re-certifies the curves, re-verifies
planted scalars and a deterministic sample of recovered k by [k]P==Q, recomputes
both lag-2 event counts and rates, prints one JSON line with ok derived."""
import sys, os, json, gzip, base64, random

here = os.path.dirname(os.path.abspath(__file__))

def is_probable_prime(n):
    if n < 2: return False
    for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % sp == 0: return n == sp
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

class Curve:
    def __init__(s,p,a,b): s.p,s.a,s.b=p,a,b
    def add(s,P,Q):
        p=s.p
        if P is None: return Q
        if Q is None: return P
        x1,y1=P; x2,y2=Q
        if x1==x2 and (y1+y2)%p==0: return None
        lam = (3*x1*x1+s.a)*pow(2*y1,-1,p)%p if P==Q else (y2-y1)*pow(x2-x1,-1,p)%p
        x3=(lam*lam-x1-x2)%p
        return (x3,(lam*(x1-x3)-y1)%p)
    def mul(s,k,P):
        R=None
        while k:
            if k&1: R=s.add(R,P)
            P=s.add(P,P); k>>=1
        return R

def load(name):
    p=os.path.join(here,name)
    if os.path.exists(p): return open(p).read()
    return gzip.decompress(base64.b64decode(open(p+".gz.b64").read())).decode()

insts=[]
for line in load("inst44.txt").splitlines():
    f=line.split()
    if len(f)!=12: continue
    bits,ci,p,a,b,r,c,px,py,qx,qy,k=(int(x) for x in f)
    insts.append(dict(ci=ci,p=p,a=a,b=b,r=r,c=c,P=(px,py),Q=(qx,qy),k=k,inst=len(insts)))

checks=dict(curves_ok=0,curves_failed=0,targets_ok=0,targets_failed=0,k_sample_ok=0,k_sample_failed=0)
curves={}
for I in insts:
    curves.setdefault(I["ci"],I)
for ci,I in curves.items():
    ok = is_probable_prime(I["p"]) and is_probable_prime(I["r"])
    nonsing = (4*I["a"]**3+27*I["b"])%I["p"]!=0
    N=I["c"]*I["r"]
    hasse=(I["p"]+1-N)**2<=4*I["p"]
    E=Curve(I["p"],I["a"],I["b"])
    if ok and nonsing and hasse and E.mul(I["r"],I["P"]) is None:
        checks["curves_ok"]+=1
    else:
        checks["curves_failed"]+=1
for I in insts:
    E=Curve(I["p"],I["a"],I["b"])
    if E.mul(I["k"],I["P"])==I["Q"]: checks["targets_ok"]+=1
    else: checks["targets_failed"]+=1

rng=random.Random(4242)
solved=[r for r in load("t1841_canon_unique.csv").splitlines()+load("t1841_agn_unique.csv").splitlines()]
sample=sorted(rng.sample(range(len(solved)),min(30,len(solved))))
E_by={}
for idx in sample:
    f=solved[idx].split(",")
    inst=int(f[0]); k=int(f[21])
    I=insts[inst]
    E=E_by.setdefault(inst,Curve(I["p"],I["a"],I["b"]))
    if E.mul(k,I["P"])==I["Q"]: checks["k_sample_ok"]+=1
    else: checks["k_sample_failed"]+=1

def cellstats(path):
    seen=set(); add=0; ev=0; n=0; cens=0
    for line in load(path).splitlines():
        f=line.split(",")
        if f[0] in seen: continue
        seen.add(f[0]); n+=1
        add+=int(f[3]); cens+=int(f[20]); ev+=int(f[5])
    return n,cens,add,ev
cn,cc,cadd,cev = cellstats("t1841_canon_unique.csv")
an,ac,aadd,aev = cellstats("t1841_agn_unique.csv")
crate = cev/cadd if cadd else 0.0

ok = (checks["curves_failed"]==0 and checks["targets_failed"]==0 and checks["k_sample_failed"]==0
      and an==200 and aev==0 and cc==0 and cn>=85 and 0.005<=crate<=0.011)
print(json.dumps(dict(ok=ok, canonical=dict(solves=cn,censored=cc,additions=cadd,lag2_events=cev,rate=crate),
                      agnostic=dict(solves=an,censored=ac,additions=aadd,lag2_events=aev),
                      theory_1_over_2J=1.0/128.0, checks=checks)))

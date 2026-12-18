#!/usr/bin/env python3
"""Stdlib-only certificate check for I-006 (T-1188). Does not search; checks k and group data."""
import json, math, sys
p=12620201406972129989; a=12219958521592574080; b=1278488562713691084
P=(6671379121773678327,5722309271444333696); Q=(11179451187766664815,1355459523490938014)
r=3155050351689503713; h=4
k=int(sys.argv[1]) if len(sys.argv)>1 else 2573776841459847497
def mr(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for w in (2,3,5,7,11,13,17,19,23,29,31,37):  # deterministic for n < 3.3e24
        x=pow(w,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def on(pt): return pt is None or (pt[1]*pt[1]-(pt[0]**3+a*pt[0]+b))%p==0
def add(A,B):
    if A is None: return B
    if B is None: return A
    if A[0]==B[0]:
        if (A[1]+B[1])%p==0: return None
        l=(3*A[0]*A[0]+a)*pow(2*A[1],-1,p)%p
    else: l=(B[1]-A[1])*pow(B[0]-A[0],-1,p)%p
    x=(l*l-A[0]-B[0])%p; return (x,(l*(A[0]-x)-A[1])%p)
def mul(n,A):
    R=None
    while n:
        if n&1: R=add(R,A)
        A=add(A,A); n>>=1
    return R
isq=math.isqrt
lo=p+1-2*isq(p)-2; hi=p+1+2*isq(p)+2
out={
 "p_prime":mr(p),"r_prime":mr(r),
 "P_on_curve":on(P),"Q_on_curve":on(Q),
 "disc_nonzero":(4*a**3+27*b*b)%p!=0,
 "P_not_inf":P is not None,
 "rP_is_O":mul(r,P) is None,   # r prime and P!=O => ord(P)=r
 "hasse_4r_in_interval":lo<=h*r<=hi,
 "hasse_width_lt_r":(hi-lo)<r,   # only one multiple of r in the interval => #E=4r
 "k_in_range":0<=k<r,
 "kP_eq_Q":mul(k,P)==Q,
}
out["k"]=str(k); out["ok"]=all(v for kk,v in out.items() if kk not in("k",))
print(json.dumps(out,separators=(",",":")))
sys.exit(0 if out["ok"] else 1)

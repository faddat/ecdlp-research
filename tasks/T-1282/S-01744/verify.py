#!/usr/bin/env python3
"""T-1282 verifier (stdlib only). Checks (1) certified optima of 1-query coherent strategies with a
d-dimensional query-support, (2) exact classical DP optima, (3) closed forms. Prints one JSON line."""
import json, math, sys, os
from fractions import Fraction
from functools import lru_cache
HERE=os.path.dirname(os.path.abspath(__file__))
def chol_ok(M,delta):
    n=len(M); L=[[0.0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            s=M[i][j]+(delta if i==j else 0.0)-sum(L[i][k]*L[j][k] for k in range(j))
            if i==j:
                if s<-1e-13: return False
                L[i][i]=math.sqrt(max(s,0.0))
            else:
                if L[j][j]<1e-7:
                    if abs(s)>1e-7: return False
                    L[i][j]=0.0
                else: L[i][j]=s/L[j][j]
    return True
def psd(M,deltas=(1e-10,1e-9,1e-8,1e-7,1e-6)):
    for d in deltas:
        if chol_ok(M,d): return d
    return None
def rho_n(r,pts,n):
    d=len(pts); R=[[0.0]*d for _ in range(d)]
    for c in range(r):
        idx=[i for i,(a,b) in enumerate(pts) if (a+b*n)%r==c]
        for i in idx:
            for j in idx: R[i][j]+=1.0/d/r
    return R
def check_quantum(cfg):
    r,d,pts=cfg["r"],cfg["d"],[tuple(p) for p in cfg["pts"]]
    assert len(pts)==d==len(set(pts)) and all(0<=a<r and 0<=b<r for a,b in pts)
    E=[cfg["E"][n*d:(n+1)*d] for n in range(r)]
    rho=[rho_n(r,pts,n) for n in range(r)]
    for n in range(r):
        assert abs(sum(rho[n][i][i] for i in range(d))*r-1)<1e-12
    dl=[]
    for n in range(r):
        for i in range(d):
            for j in range(d): assert abs(E[n][i][j]-E[n][j][i])<1e-12
        dl.append(psd(E[n]))
    S=[[sum(E[n][i][j] for n in range(r)) for j in range(d)] for i in range(d)]
    IS=[[(1.0 if i==j else 0.0)-S[i][j] for j in range(d)] for i in range(d)]
    ok_primal=None not in dl and psd(IS) is not None
    val=sum(E[n][i][j]*rho[n][i][j] for n in range(r) for i in range(d) for j in range(d))
    Y=[[sum(sum(rho[n][i][k]*E[n][k][j] for k in range(d)) for n in range(r)) for j in range(d)] for i in range(d)]
    asym=max(abs(Y[i][j]-Y[j][i]) for i in range(d) for j in range(d))
    Ys=[[(Y[i][j]+Y[j][i])/2 for j in range(d)] for i in range(d)]
    dd=None
    for delta in (1e-10,1e-9,1e-8,1e-7,1e-6):
        if all(chol_ok([[Ys[i][j]-rho[n][i][j] for j in range(d)] for i in range(d)],delta) for n in range(r)):
            dd=delta; break
    ub=sum(Ys[i][i] for i in range(d))+(d*dd if dd else 1e9)
    return ok_primal, val, ub, asym
def classical(r,K):
    pts=[(a,b) for a in range(r) for b in range(r)]
    @lru_cache(None)
    def V(qs,cons,k):
        if len(cons)<=1: return len(cons)
        best=1
        if k==0: return best
        for p in pts:
            if p in qs: continue
            g={}
            for n in cons:
                c=(p[0]+p[1]*n)%r
                g.setdefault(frozenset(q for q in qs if (q[0]+q[1]*n)%r==c),[]).append(n)
            t=sum(V(tuple(sorted(qs+(p,))),frozenset(x),k-1) for x in g.values())
            if t>best: best=t
        return best
    return [Fraction(V((),frozenset(range(r)),k),r) for k in range(K+1)]
def formula(r,k): return min(Fraction(1),Fraction(1,r) if k<2 else Fraction(k*(k-1)//2+1,r))
def main():
    data=json.load(open(os.path.join(HERE,"qdata.json")))
    out={"ok":True}; q={}
    full={}
    for cfg in data:
        ok,val,ub,asym=check_quantum(cfg)
        good= ok and abs(val-cfg["value"])<1e-8 and ub-val<5e-6 and asym<1e-6
        out["ok"]&=bool(good)
        key=f'r{cfg["r"]}_d{cfg["d"]}'
        q[key]=round(val,6)
        if cfg["d"]==cfg["r"]**2:
            full[key]=abs(val-(1-1/cfg["r"]+1/cfg["r"]**2))<1e-8
    out["quantum_q1_value"]=q
    out["full_support_matches_1-1/r+1/r2"]=full
    out["ok"]&=all(full.values()) and len(full)==2
    cl={}; match=True
    for r,K in ((3,5),(5,4),(7,3),(11,2),(13,2)):
        v=classical(r,K)
        match&=all(v[k]==formula(r,k) for k in range(K+1))
        cl[str(r)]=[str(x) for x in v]
    out["classical_exact_by_k_queries"]=cl
    out["classical_matches_min(1,(C(k,2)+1)/r)"]=match
    out["ok"]&=match
    print(json.dumps(out,separators=(",",":")))
main()

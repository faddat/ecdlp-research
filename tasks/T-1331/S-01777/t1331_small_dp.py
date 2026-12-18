#!/usr/bin/env python3
"""T-1331: exact adaptive DP for G2-invariant x-only degree<=D predicates.
Secret s in Z_r (Q_0=O); a query is a nonzero univariate g(x) of degree<=D,
oracle YES iff g(x(Q_s))=0 (O always NO). Canonical classes = same zero set.
U_0(C)=1 for C nonempty; U_t(C)=max_S U_{t-1}(C&S)+U_{t-1}(C\\S), S from the
exhaustive x-only zero-set class list. Imports T-1315's certified curves/core.
"""
import json, hashlib, sys
from functools import lru_cache
from t1331_core import CURVES, points, rank

def rank_rows(rows,p):
    M=[row[:] for row in rows]; m=len(M); n=len(M[0]) if m else 0; rr=0
    for c in range(n):
        piv=next((i for i in range(rr,m) if M[i][c]%p),None)
        if piv is None:continue
        M[rr],M[piv]=M[piv],M[rr]
        inv=pow(M[rr][c],p-2,p); M[rr]=[(v*inv)%p for v in M[rr]]
        for i in range(m):
            if i!=rr and M[i][c]%p:
                f=M[i][c]; M[i]=[(M[i][j]-f*M[rr][j])%p for j in range(n)]
        rr+=1
        if rr==m:break
    return rr

def eval_xmatrix(pts,D,p): return [[pow(pt[0],i,p) for i in range(D+1)] for pt in pts[1:]]

def zero_sets_x(r,D,p,pts):
    M=eval_xmatrix(pts,D,p); n=r-1; k=rank_rows(M,p); out=[]
    for mask in range(1<<n):
        rows=[M[i] for i in range(n) if mask>>i&1]; rk=rank_rows(rows,p)
        if rk>=k: continue
        if all(rank_rows(rows+[M[t]],p)>rk for t in range(n) if not(mask>>t&1)):
            out.append(mask)
    return out,k

def full_mask(r,m): return sum(1<<(i+1) for i in range(r-1) if m>>i&1)
def g2_bound(r,D,t):
    raw=1+sum(min(2*D,2**(t-i)) for i in range(1,t+1))
    return min(r,raw)

def compute_cell(r,D,tmax=3,general=None):
    p=CURVES[r][0]; pts=points(r,CURVES[r]); masks,k=zero_sets_x(r,D,p,pts)
    ALL=(1<<r)-1; Sm=sorted(set(full_mask(r,m) for m in masks)); Sm=[S for S in Sm if S and S!=ALL]
    choice={}
    @lru_cache(None)
    def U(C,t):
        if t==0:return 1 if C else 0
        best=1; bestS=None; upper=min(1<<t,C.bit_count())
        for S in Sm:
            a=C&S; b=C&(ALL^S)
            if a==0 or b==0:continue
            v=U(a,t-1)+U(b,t-1)
            if v>best:best=v;bestS=S
            if best==upper:break
        if bestS is not None:choice[(C,t)]=bestS
        return best
    vals=[U(ALL,t) for t in range(tmax+1)]
    def tree(C,t):
        if t==0 or U(C,t)<=1:return {'leaf': (C&-C).bit_length()-1 if C else None}
        S=choice[(C,t)]
        return {'cand':C,'split':S,'yes':tree(C&S,t-1),'no':tree(C&(ALL^S),t-1)}
    trees=[tree(ALL,t) for t in range(tmax+1)]
    bound=[g2_bound(r,D,t) for t in range(tmax+1)]
    genvl=general[(r,D)] if general else [None]*4
    return dict(p=p,r=r,D=D,dim=k,num_classes=len(masks),families=masks,
      family_digest=hashlib.sha256(','.join(map(str,sorted(full_mask(r,m) for m in masks))).encode()).hexdigest(),
      values=vals,trees=trees,g2_bound=bound,slack_vs_g2=[bound[t]-vals[t] for t in range(tmax+1)],
      success_fraction=[f'{vals[t]}/{r}' for t in range(tmax+1)],general_t1315=genvl,
      diff_general_minus_g2=[genvl[t]-vals[t] for t in range(tmax+1)])

def main():
    REF=json.load(open('t1331_general_ref.json')); general={ (int(k.split('_')[0]),int(k.split('_')[1])):v for k,v in REF.items() }
    out={'grid':{'r':[5,7,11,13],'D':[1,2,3],'t':[0,1,2,3]},'cells':[]}
    for r in (5,7,11,13):
        for D in (1,2,3):
            c=compute_cell(r,D,3,general);out['cells'].append(c);print('cell',r,D,c['dim'],c['num_classes'],c['values'],flush=True)
    json.dump(out,open('t1331_results.json','w'),separators=(',',':'))
    print('wrote',len(out['cells']),'cells')
if __name__=='__main__':main()

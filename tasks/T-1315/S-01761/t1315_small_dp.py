#!/usr/bin/env python3
"""T-1315 exact adaptive DP for degree<=D coordinate-predicate oracle.
Model: secret s in Z_r (point O at index 0), query any nonzero polynomial F of total
degree<=D in affine coordinate functions on E; answer is 1 iff F(x(sP),y(sP))=0
(O always answers 0). Two F are one canonical class iff same zero set. For
D=1,2,3 we enumerate every zero-set class by finite-field linear algebra, then
compute the optimal adaptive success count U_t (max secrets solved) by
U_0(C)=1 and U_t(C)=max_S U_{t-1}(C cap S)+U_{t-1}(C minus S).  All rational
success probabilities are U_t/r. Pure stdlib.
"""
import json, hashlib, sys
from functools import lru_cache
from t1315_core import CURVES, add, mul, points, rank

def isprime(n):
    if n<2:return False
    i=2
    while i*i<=n:
        if n%i==0:return False
        i+=1
    return True

def exps_of(D): return [(i,j) for i in range(D+1) for j in range(D+1-i)]
def eval_matrix(pts,D,p):
    ex=exps_of(D); return [ [pow(x,i,p)*pow(y,j,p)%p for i,j in ex] for (x,y) in pts[1:] ]

def zero_sets(r,D,p,pts):
    """all masks over indices s=1..r-1 that are exactly zero sets of a
    nonzero degree<=D polynomial; returns (sorted list masks, dim image)."""
    M=eval_matrix(pts,D,p); n=r-1; k=rank(M,p)
    out=[]
    for mask in range(1<<n):
        rows=[M[i] for i in range(n) if mask>>i&1]
        rk=rank(rows,p)
        if rk>=k: continue
        ok=True
        for t in range(n):
            if mask>>t&1: continue
            if rank(rows+[M[t]],p)==rk: ok=False; break
        if ok: out.append(mask)
    return out,k

def full_mask(r,m):  return sum(1<<(i+1) for i in range(r-1) if m>>i&1)
def strategy_digest(tree):
    return hashlib.sha256(json.dumps(tree,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def compute_cell(r,D,tmax=3):
    p=CURVES[r][0]; pts=points(r,CURVES[r]); masks,k=zero_sets(r,D,p,pts)
    ALL=(1<<r)-1
    Sm=sorted(set(full_mask(r,m) for m in masks))
    Sm=[S for S in Sm if S and S!=ALL]        # ignore always-true/always-false predicates
    choice={}
    @lru_cache(None)
    def U(C,t):
        if t==0: return 1 if C else 0
        best=1; bestS=None
        upper=min(1<<t, C.bit_count())
        for S in Sm:                           # deterministic sorted tie: first max
            a=C&S; b=C&(ALL^S)
            if a==0 or b==0: continue
            v=U(a,t-1)+U(b,t-1)
            if v>best: best=v; bestS=S
            if best==upper: break
        if bestS is not None: choice[(C,t)]=bestS
        return best
    vals=[U(ALL,t) for t in range(tmax+1)]
    def tree(C,t):
        if t==0 or U(C,t)<=1:
            # leaf: output lowest set bit (0 for O when present)
            return {'leaf': (C & -C).bit_length()-1 if C else None}
        S=choice[(C,t)]
        return {'cand':C,'split':S,'yes':tree(C&S,t-1),'no':tree(C&(ALL^S),t-1)}
    trees=[tree(ALL,t) for t in range(tmax+1)]
    return dict(p=p,r=r,D=D,dim=k,num_classes=len(masks),families=masks,
                family_digest=hashlib.sha256(','.join(map(str,sorted(full_mask(r,m) for m in masks))).encode()).hexdigest(),
                values=vals, trees=trees)

def bezout_cap_t(r,D,t):
    """Upper bound only from <=3D zero set size (Bezout), exact small recurrence."""
    B=min(3*D,r-1)
    from functools import lru_cache
    @lru_cache(None)
    def G(t,n):
        if n==0:return 0
        if t==0:return 1
        best=1
        for s in range(1,min(B,n-1)+1):
            best=max(best,G(t-1,s)+G(t-1,n-s))
        return best
    return G(t,r)

def main():
    out={'grid':{'r':[5,7,11,13],'D':[1,2,3],'t':[0,1,2,3]},'cells':[]}
    for r in (5,7,11,13):
        for D in (1,2,3):
            c=compute_cell(r,D,3); out['cells'].append(c)
            print('cell',r,D,'dim',c['dim'],'classes',c['num_classes'],'U',c['values'],'cap', [bezout_cap_t(r,D,t) for t in range(4)],file=sys.stderr)
    json.dump(out,open('t1315_results.json','w'),separators=(',',':'))
    print('wrote',len(out['cells']),'cells',sum(len(c['values']) for c in out['cells']),'values')
if __name__=='__main__': main()

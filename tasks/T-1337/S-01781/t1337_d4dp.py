#!/usr/bin/env python3
"""T-1337: exact D=4 coordinate-predicate DP on r=5,7,11,13, t=0..4."""
import json,hashlib,sys,time
from functools import lru_cache
from t1337_core import CURVES, add, mul, points, rank

def isprime(n):
    if n<2:return False
    i=2
    while i*i<=n:
        if n%i==0:return False
        i+=1
    return True

def exps_of(D): return [(i,j) for i in range(D+1) for j in range(D+1-i)]
def eval_matrix(pts,D,p):
    ex=exps_of(D); return [[pow(x,i,p)*pow(y,j,p)%p for i,j in ex] for (x,y) in pts[1:]]

def zero_sets(r,D,p,pts,M=None):
    n=r-1
    if M is None: M=eval_matrix(pts,D,p)
    k=rank(M,p); out=[]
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

def full_mask(r,m): return sum(1<<(i+1) for i in range(r-1) if m>>i&1)

def compute_cell(r,D,tmax=4):
    p=CURVES[r][0]; pts=points(r,CURVES[r]); masks,k=zero_sets(r,D,p,pts)
    ALL=(1<<r)-1; Sm=sorted(set(full_mask(r,m) for m in masks))
    Sm=[S for S in Sm if S and S!=ALL]
    choice={}
    @lru_cache(None)
    def U(C,t):
        if t==0: return 1 if C else 0
        best=1; bestS=None; upper=min(1<<t,C.bit_count())
        for S in Sm:
            a=C&S; b=C&(ALL^S)
            if a==0 or b==0: continue
            v=U(a,t-1)+U(b,t-1)
            if v>best: best=v; bestS=S
            if best==upper: break
        if bestS is not None: choice[(C,t)]=bestS
        return best
    vals=[U(ALL,t) for t in range(tmax+1)]
    def tree(C,t):
        if t==0 or U(C,t)<=1: return {'leaf':(C&-C).bit_length()-1 if C else None}
        S=choice[(C,t)]; return {'cand':C,'split':S,'yes':tree(C&S,t-1),'no':tree(C&(ALL^S),t-1)}
    trees=[tree(ALL,t) for t in range(tmax+1)]
    return dict(p=p,r=r,D=D,dim=k,num_classes=len(masks),families=masks,
      family_digest=hashlib.sha256(','.join(map(str,sorted(full_mask(r,m) for m in masks))).encode()).hexdigest(),
      values=vals,trees=trees)

def main():
    t0=time.time(); out={'grid':{'r':[5,7,11,13],'D':[4],'t':[0,1,2,3,4]},'cells':[]}
    for r in (5,7,11,13):
        c=compute_cell(r,4,4); out['cells'].append(c)
        print('cell',r,4,'dim',c['dim'],'classes',c['num_classes'],'U',c['values'],'sec',round(time.time()-t0,1),file=sys.stderr,flush=True)
    json.dump(out,open('t1337_results.json','w'),separators=(',',':'))
    print('wrote',len(out['cells']),'cells',sum(len(c['values']) for c in out['cells']),'values time',round(time.time()-t0,2))
if __name__=='__main__': main()

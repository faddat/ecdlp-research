#!/usr/bin/env python3
"""T-1494 verifier: re-do the restricted exhaustive support<=2 agreement maxima,
recompute interpolation-subset upper bounds, and check all stored witnesses."""
import json
from t1492_spectrum import xlist,interp
from t1494_sparsity import power_table,best1,best2

def main():
 D=json.load(open('t1492_results.json')); R=json.load(open('t1494_results.json'))
 assert R['selected_idx']==[0,2,1,4] and len(R['curves'])==4
 for C in R['curves']:
  row=D['rows'][C['i']]; p=row['p'];r=row['r'];h=row['h']; assert C['p']==p and C['r']==r and C['h']==h
  for lab in ('j0','jneq'):
   xs=xlist(tuple(row['P']),p,0,r) if lab=='j0' else xlist(tuple(row['control_jneq']['P']),p,row['control_jneq']['a'],r)
   ys=list(range(1,h+1)); pw=power_table(xs,p)
   s=C[lab]; b1,w1=best1(pw,ys,p,h); b2,w2=best2(pw,ys,p,h)
   assert s['best1']==b1 and s['best2']==b2
   # check stored witnesses (shape and agreement)
   i,val,cnt=w1; assert sum(1 for t in range(h) if val*pw[t][i]%p==ys[t])==cnt==b1
   i,j,c1,c2=w2; assert sum(1 for t in range(h) if (c1*pw[t][i]+c2*pw[t][j])%p==ys[t])==b2
   for q in s['rows']:
    f=q['frac']; N=q['N']; assert N==int(f*h)
    if f==1.0:
     co,_=interp(xs,ys,p); nz=sum(1 for c in co if c%p); assert q['exact']==nz==q['lb']==q['ub']
     continue
    lb=1 if b1>=N else (2 if b2>=N else 3)
    assert q['lb']==lb
    if q['exact'] is not None and q['exact']==3 and q.get('witness3') is None:
     # exact3 when derived from b2>=N (exact==2) is separate; support3 witness only
     raise AssertionError('exact 3 without witness')
    if q.get('witness3'):
     w=q['witness3']; T=w['T']; cc=w['c']; agree=w['agree']
     assert len(T)==3 and len(cc)==3 and all(v%p for v in cc) and agree>=N
     assert sum(1 for t in range(h) if sum(cc[k]*pw[t][T[k]] for k in range(3))%p==ys[t])==agree
     assert q['exact']==3 and lb<=3
    else:
     assert q['exact']==(2 if lb==2 else (1 if lb==1 else None))
    # recompute interpolation-subset upper bound (first N plus 200 seeded random subsets)
    if f<1.0:
     A=sum(1 for c in interp(xs[:N],ys[:N],p)[0] if c%p)
     import random
     rng=random.Random(1494000+C['i']*31+(0 if lab=='j0' else 17)+int(f*100))
     for _ in range(200):
      ind=sorted(rng.sample(range(h),N)); co,_=interp([xs[t] for t in ind],[ys[t] for t in ind],p); A=min(A,sum(1 for c in co if c%p))
     assert q['ub']==A
     if q['exact'] is not None: assert q['ub']>=q['exact']
     else: assert q['ub']>=q['lb']
 print(json.dumps({'ok':True,'curves':4,'sides':2,'grid':32,'exact_cells':sum(1 for C in R['curves'] for lab in ('j0','jneq') for q in C[lab]['rows'] if q.get('exact') is not None)},separators=(',',':')))
if __name__=='__main__': main()

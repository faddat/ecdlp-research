#!/usr/bin/env python3
"""T-1494 partial exact analysis: for four R34.1 curves (and matched j!=0),
N=floor(f*h) for f in {1/4,1/2,3/4,1}; exact max agreement of supports <=1,2
(all supports), deterministic interpolation-subset upper bounds, and support-3
search witnesses for the 1/4 target. Outcome is inconclusive for f<1 where
only lower/upper bounds are supplied."""
import json,itertools,random,time
from t1492_spectrum import xlist,interp
D=json.load(open('t1492_results.json')); IDX=[0,2,1,4]; FR=[.25,.5,.75,1.0]
def power_table(xs,p):
 h=len(xs); return [[pow(x,k,p) for k in range(h)] for x in xs]
def best1(pw,ys,p,h):
 b=0; wit=None
 for i in range(h):
  dd={}
  for j in range(h):
   if pw[j][i]:
    v=ys[j]*pow(pw[j][i],p-2,p)%p; dd[v]=dd.get(v,0)+1
  if dd:
   mx=max(dd.values())
   if mx>b: b=mx; wit=(i,max(dd,key=dd.get),mx)
 return b,wit
def best2(pw,ys,p,h):
 b=0; wit=None
 for i in range(h):
  for j in range(i+1,h):
   seen=set()
   for a,bb in itertools.combinations(range(h),2):
    det=(pw[a][i]*pw[bb][j]-pw[a][j]*pw[bb][i])%p
    if not det:continue
    c1=(ys[a]*pw[bb][j]-ys[bb]*pw[a][j])*pow(det,p-2,p)%p
    c2=(pw[a][i]*ys[bb]-pw[bb][i]*ys[a])*pow(det,p-2,p)%p
    if c1==0 and c2==0: continue
    if (c1,c2) in seen: continue
    seen.add((c1,c2))
    cnt=sum(1 for t in range(h) if (c1*pw[t][i]+c2*pw[t][j])%p==ys[t])
    if cnt>b: b=cnt; wit=(i,j,c1,c2)
 return b,wit
def solve3(rows,p):
 A=[list(r[0])+[r[1]] for r in rows]; n=3
 for c in range(n):
  q=None
  for i in range(c,n):
   if A[i][c]%p: q=i;break
  if q is None:return None
  A[c],A[q]=A[q],A[c]; inv=pow(A[c][c],p-2,p); A[c]=[v*inv%p for v in A[c]]
  for i in range(n):
   if i!=c and A[i][c]%p:
    f=A[i][c]; A[i]=[(A[i][j]-f*A[c][j])%p for j in range(n+1)]
 return [A[i][n] for i in range(n)]
def search3(pw,ys,p,h,target,seed,tries=20000):
 rng=random.Random(seed)
 for _ in range(tries):
  T=sorted(rng.sample(range(h),3)); pts=rng.sample(range(h),3)
  rows=[([pw[j][i] for i in T],ys[j]) for j in pts]
  cc=solve3(rows,p)
  if cc is None or all(v==0 for v in cc):continue
  cnt=sum(1 for j in range(h) if sum(cc[t]*pw[j][T[t]] for t in range(3))%p==ys[j])
  if cnt>=target: return {'T':T,'c':cc,'agree':cnt}
 return None
def upper_interp(xs,ys,p,N,h,seed):
 best=sum(1 for c in interp(xs[:N],ys[:N],p)[0] if c%p)
 rng=random.Random(seed)
 for _ in range(200):
  inds=sorted(rng.sample(range(h),N))
  co,_=interp([xs[j] for j in inds],[ys[j] for j in inds],p)
  best=min(best,sum(1 for c in co if c%p))
 return best
def main():
 t0=time.time(); out={'selected_idx':IDX,'curves':[]}
 for pos,ii in enumerate(IDX):
  row=D['rows'][ii]; p=row['p'];r=row['r'];h=row['h']; rec={'i':ii,'p':p,'r':r,'h':h}
  for lab,xs in [('j0',xlist(tuple(row['P']),p,0,r)),('jneq',xlist(tuple(row['control_jneq']['P']),p,row['control_jneq']['a'],r))]:
   ys=list(range(1,h+1)); pw=power_table(xs,p); b1,w1=best1(pw,ys,p,h); b2,w2=best2(pw,ys,p,h)
   ss={'best1':b1,'witness1':w1,'best2':b2,'witness2':w2,'rows':[]}
   for fidx,f in enumerate(FR):
    N=int(f*h)
    if f==1.0:
     co,_=interp(xs,ys,p); nz=sum(1 for c in co if c%p); q={'frac':f,'N':N,'exact':nz,'lb':nz,'ub':nz,'note':'full unique interpolant'}
    else:
     if b1>=N: lb=1
     elif b2>=N: lb=2
     else: lb=3
     exact=lb if (b1>=N or b2>=N) else None
     w3=None
     if f==.25 and exact is None:
      w3=search3(pw,ys,p,h,N,1480000+ii*10+(0 if lab=='j0' else 5))
      if w3 is not None: exact=3
     ub=upper_interp(xs,ys,p,N,h,1494000+ii*31+(0 if lab=='j0' else 17)+int(f*100))
     q={'frac':f,'N':N,'exact':exact,'lb':lb,'ub':ub,'witness3':w3,'note':'lb from exhaustive supports <=2'+((' + support3 witness' if w3 else ''))}
    ss['rows'].append(q)
   rec[lab]=ss
  out['curves'].append(rec); print(p,h,[ (q['frac'],q['exact'],q['lb'],q['ub']) for q in rec['j0']['rows']],flush=True)
 out['seconds']=round(time.time()-t0,1); json.dump(out,open('t1494_results.json','w'),separators=(',',':'))
 print('DONE',out['seconds'])
if __name__=='__main__': main()

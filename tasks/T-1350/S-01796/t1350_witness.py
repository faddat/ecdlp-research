#!/usr/bin/env python3
"""T-1350: certify every accepted subset-mask of T-1315/T-1337 by finding an
explicit coefficient vector c with (Mc)_s=0 iff s is in the mask. Pure stdlib."""
import json,itertools,random,time,zlib,base64
from t1315_core import CURVES, points, rank

def exps(D): return [(i,j) for i in range(D+1) for j in range(D+1-i)]
def matrix(r,D):
 p=CURVES[r][0]; pts=points(r,CURVES[r]); ex=exps(D)
 M=[[pow(x,i,p)*pow(y,j,p)%p for i,j in ex] for x,y in pts[1:]]
 return p,M,len(ex)

def rref(A,p):
 A=[row[:] for row in A]; n=len(A); K=len(A[0]) if n else 0; piv=[]; row=0
 for c in range(K):
  q=None
  for i in range(row,n):
   if A[i][c]%p: q=i; break
  if q is None: continue
  A[row],A[q]=A[q],A[row]; inv=pow(A[row][c],p-2,p); A[row]=[(v*inv)%p for v in A[row]]
  for i in range(n):
   if i!=row and A[i][c]%p:
    f=A[i][c]; A[i]=[(A[i][j]-f*A[row][j])%p for j in range(K)]
  piv.append(c); row+=1
  if row==n: break
 return A,piv

def nullbasis(Ms,p,K):
 A,piv=rref(Ms,p); ps=set(piv); free=[c for c in range(K) if c not in ps]
 B=[]
 for fc in free:
  v=[0]*K; v[fc]=1
  for i,pc in enumerate(piv): v[pc]=(-A[i][fc])%p
  B.append(v)
 return B

def find_witness(d,F,p,key):
 if d==0: return None
 if d==1:
  return (1,) if all(f[0]%p for f in F) else None
 if d<=3:
  for y in itertools.product(range(p),repeat=d):
   if all(sum(f[j]*y[j] for j in range(d))%p for f in F): return y
  return None
 rng=random.Random((key*0x9E3779B1+0x1350)&0xffffffff)
 for _ in range(2000):
  y=tuple(rng.randrange(p) for _ in range(d))
  if all(sum(f[j]*y[j] for j in range(d))%p for f in F): return y
 return None

def main():
 d15=json.load(open('t1315_results.json'))['cells']; d14=json.load(open('t1337_results.json'))['cells']
 cells={(c['r'],c['D']):c['families'] for c in d15}
 for c in d14: cells[(c['r'],c['D'])]=c['families']
 out={'cells':{},'no_witness':[]}
 allbits=[]; meta=[]; n=0; t0=time.time()
 for (r,D),masks in sorted(cells.items()):
  p,M,K=matrix(r,D); nrow=r-1; k=rank(M,p); good=0
  for mask in masks:
   S=[i for i in range(nrow) if mask>>i&1]
   B=nullbasis([M[i] for i in S],p,K); d=len(B)
   outside=[i for i in range(nrow) if not(mask>>i&1)]
   F=[[sum(M[t][j]*b[j] for j in range(K))%p for b in B] for t in outside]
   y=find_witness(d,F,p,hash((r,D,mask))&0xffffffff)
   if y is None:
    out['no_witness'].append([r,D,mask]); continue
   c=[sum(y[j]*B[j][kk] for j in range(d))%p for kk in range(K)]
   assert all(sum(M[i][kk]*c[kk] for kk in range(K))%p==0 for i in S)
   assert all(sum(M[i][kk]*c[kk] for kk in range(K))%p!=0 for i in outside)
   # store y coordinates only; verifier reconstructs B from mask and checks
   meta.append((r,D,mask,d)); allbits.append(bytes(y)); good+=1; n+=1
  out['cells'][f'{r},{D}']={'accepted':len(masks),'witnesses':good}
 out['total_masks']=n; out['time_s']=round(time.time()-t0,2)
 # compress witness y values as bytes (p<=7<256)
 raw=b''.join(bytes(y) for y in allbits)
 out['witness_bytes_b64']=base64.b64encode(zlib.compress(raw,9)).decode()
 out['witness_meta']=meta
 json.dump(out,open('t1350_results.json','w'),separators=(',',':'))
 print('done',n,'bad',out['no_witness'][:5],'time',round(time.time()-t0,2),'json',len(open('t1350_results.json').read()))
if __name__=='__main__': main()

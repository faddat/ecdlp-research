import random,time
from t1009_explore import pat_count

def qval(q,n,r):return (q[0]*n*n+q[1]*n+q[2])%r
def search(r,t,target,maxit,seed):
 rng=random.Random(seed); best=0; bestdata=None; t0=time.time()
 for it in range(maxit):
  u=[rng.randrange(r) for _ in range(3)]; v=[rng.randrange(r) for _ in range(3)]
  H=[qval(u,n,r)*qval(v,n,r)%r for n in range(r)]
  C=[[rng.randrange(r) for _ in range(4)] for _ in range(4)]
  L=[]
  for row in C:
   L.append(tuple((row[0]+row[1]*n+row[2]*n*n+row[3]*H[n])%r for n in range(r)))
  if len(set(L))<t: continue
  sc=pat_count(L,r)
  if sc>best:
   best=sc;bestdata={'r':r,'t':t,'k':2,'patterns':sc,'score_num':sc,'score_den':r,'optimum':f'{sc}/{r}' if sc<r else '1','certificate_type':'two_product_span','u':u,'v':v,'label_coeffs':C}; print('r',r,'newbest',best,'it',it,flush=True)
   if best>=target: return bestdata
 print('DONE',r,best,'seconds',round(time.time()-t0,1))
 return bestdata
if __name__=='__main__':
 import json
 got={}
 for r,maxit in [(7,300000),(11,300000)]:
  d=search(r,4,r,maxit,1234+r)
  if d and d['patterns']==r: got[r]=d
 json.dump(got,open('t1009_k2_certs_r7_r11.json','w'),indent=1)
 print('saved',got.keys())

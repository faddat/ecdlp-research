import json,random,itertools,time
from t1009_explore import pat_count
from t1009_local_k1 import climb
from t1009_test_k1 import search as search_k1

def aff_vals(a,b,r): return tuple((a*n+b)%r for n in range(r))
def quad_vals(c,r): a,b,d=c; return tuple((a*n*n+b*n+d)%r for n in range(r))
def all_aff(r): return {(a,b):aff_vals(a,b,r) for a in range(r) for b in range(r)}
def all_quad(r): return {(a,b,c):quad_vals((a,b,c),r) for a in range(r) for b in range(r) for c in range(r)}
def find_aff(r,t,target,rng):
 D=all_aff(r); keys=list(D); vals=list(D.values())
 while True:
  K=rng.sample(keys,t); L=[D[k] for k in K]
  if pat_count(L,r)>=target: return K,L

def k1_from_values(L,r):
 D=all_quad(r); inv={v:k for k,v in D.items()}
 return [list(inv[tuple(x)]) for x in L]

def main():
 rng=random.Random(424242); certs=[]
 for r in [5,7,11,13]:
  for t in range(1,10):
   target=min(r,1+t*(t-1)//2)
   K,L=find_aff(r,t,target,rng); score=pat_count(L,r); assert score==target
   certs.append({'r':r,'t':t,'k':0,'score_num':score,'score_den':r,'patterns':score,'optimum':f'{score}/{r}','certificate_type':'affine','labels':[list(k) for k in K]})
   if score==r: break
 print('k0 done',len(certs),flush=True)
 # k1 t1,t2 use past k0 (same labels); t3 all r via quadratic search
 for r in [5,7,11,13]:
  # t1,t2 copy k0 certificate (k1 allows <=1 product, includes linear labels)
  for t in (1,2):
   q=next(c for c in certs if c['r']==r and c['t']==t and c['k']==0)
   certs.append({**q,'k':1,'certificate_type':'affine (also <=1 product)'})
  # find t3 score5
  D=all_quad(r); vals=list(D.values()); best=0; bestL=None
  for it in range(200000):
   L=rng.sample(vals,3); sc=pat_count(L,r)
   if sc>best: best=sc; bestL=L
   if best==min(r,5): break
  assert best==min(r,5),(r,best)
  certs.append({'r':r,'t':3,'k':1,'score_num':best,'score_den':r,'patterns':best,'optimum':f'{best}/{r}','certificate_type':'quadratic','labels':k1_from_values(bestL,r)})
 print('k1 t3 done',flush=True)
 # k1 t4 r7 target7; r11/r13 target10 from local-hill result / direct search
 for r,target in [(7,7),(11,10),(13,10)]:
  b,L=search_k1(r,4,100000 if r>7 else 30000,seed=100*r+4)
  assert b==target,(r,b)
  certs.append({'r':r,'t':4,'k':1,'score_num':b,'score_den':r,'patterns':b,'optimum':f'{b}/{r}','certificate_type':'quadratic','labels':k1_from_values(L,r)})
 print('k1 t4 done',flush=True)
 # k1 t5 success 1 for r11,13 via the local climb used earlier
 for r in [11,13]:
  b,L=climb(r,5,30,3000,seed=10000+r*100+5)
  assert b==r,(r,b)
  certs.append({'r':r,'t':5,'k':1,'score_num':r,'score_den':r,'patterns':r,'optimum':'1','certificate_type':'quadratic','labels':k1_from_values(L,r)})
 print('k1 t5 done',flush=True)
 json.dump(certs,open('t1009_certificates.json','w'),indent=1)
 print('saved',len(certs))
if __name__=='__main__': main()

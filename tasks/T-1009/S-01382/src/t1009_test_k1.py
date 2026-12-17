import random,sys
from t1009_explore import pat_count

def quad(a,b,c,r): return tuple((a*n*n+b*n+c)%r for n in range(r))

def search(r,t,iters=100000,seed=1):
 rng=random.Random(seed); qs=[quad(a,b,c,r) for a in range(r) for b in range(r) for c in range(r)]
 # discard duplicates? polynomial functions degree<r mostly distinct; for r=5 degree2 unique
 best=0; bestL=None
 for it in range(iters):
  L=rng.sample(qs,t); c=pat_count(L,r)
  if c>best: best=c; bestL=L
  if best==min(r,2*t*(t-1)//2+1): break
 return best,bestL
if __name__=='__main__':
 for r in [5,7,11,13]:
  for t in range(1,5):
   it=50000 if r>=11 else 20000
   b,L=search(r,t,it,seed=100*r+t)
   print('r',r,'t',t,'best',b,'bound',min(r,t*(t-1)+1),'ratio',round(b/r,3),'iters',it)

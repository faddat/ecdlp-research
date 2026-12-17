import random,math,time,sys
from t1009_explore import pat_count

def quads(r):
 return [tuple((a*n*n+b*n+c)%r for n in range(r)) for a in range(r) for b in range(r) for c in range(r)]
def run(r,restarts=100,steps=20000,seed=1):
 rng=random.Random(seed); V=quads(r); nf=len(V); best=0; bestL=None
 for re in range(restarts):
  # initialize 4 random quads
  L=rng.sample(V,4); cur=pat_count(L,r); T=1.2
  for st in range(steps):
   k=rng.randrange(4); ni=rng.randrange(nf); old=L[k]; L2=L.copy(); L2[k]=V[ni]; sc=pat_count(L2,r)
   if sc>cur or (sc==cur and rng.random()<0.3) or (sc<cur and rng.random()<math.exp((sc-cur)/T)*0.05):
    L=L2;cur=sc
   T*=0.99985
   if cur>best:
    best=cur;bestL=L[:]; print('r',r,'newbest',best,'restart',re,'step',st,flush=True)
    if best>=11: return best,bestL
 return best,bestL
if __name__=='__main__':
 for r in [11,13]:
  t=time.time(); b,L=run(r,restarts=120,steps=15000,seed=20261221+r); print('RESULT r',r,b,'time',round(time.time()-t,1))

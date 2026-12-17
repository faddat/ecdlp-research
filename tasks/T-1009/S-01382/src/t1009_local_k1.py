import random,time,sys,math
from t1009_explore import pat_count

def quads(r): return [(a,b,c) for a in range(r) for b in range(r) for c in range(r)]
def vals(q,r): a,b,c=q; return tuple((a*n*n+b*n+c)%r for n in range(r))

def climb(r,t,restarts=30,steps=5000,seed=1,cap=None):
 rng=random.Random(seed); qs=quads(r); vs=[vals(q,r) for q in qs]
 best=0; bestL=None
 for re in range(restarts):
  # start with random t values; then coordinate ascent over random mutations
  ids=rng.sample(range(len(vs)),t); L=[vs[i] for i in ids]; cur=pat_count(L,r); T=0.5
  for st in range(steps):
   k=rng.randrange(t); old=L[k]; ni=rng.randrange(len(vs)); L2=L.copy(); L2[k]=vs[ni]; sc=pat_count(L2,r)
   if sc>=cur or rng.random()<0.01:
    L=L2; cur=sc
   if cur>best: best=cur; bestL=L[:]; print('r',r,'t',t,'newbest',best,'restart',re,'step',st,flush=True)
   if best==min(r,math.comb(t,2)*2+1) or (cap and best>=cap): break
  if best==min(r,math.comb(t,2)*2+1) or (cap and best>=cap): break
 return best,bestL

if __name__=='__main__':
 for r,t in [(7,3),(11,3),(11,4),(13,4),(11,5),(13,5)]:
  t0=time.time(); print('START',r,t); b,L=climb(r,t,30,3000,seed=10000+r*100+t); print('RESULT',r,t,b,'time',round(time.time()-t0,1),flush=True)

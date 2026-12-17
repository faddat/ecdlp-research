import random,time
from t1009_explore import pat_count

def qval(q,r,n):
 a,b,c=q; return (a*n*n+b*n+c)%r

def make_space(r,rng):
 # after first multiplication we have span{1,n,n^2}; second gives h=u*v for quadratics u,v
 u=tuple(rng.randrange(r) for _ in range(3)); v=tuple(rng.randrange(r) for _ in range(3))
 h=tuple((qval(u,r,n)*qval(v,r,n))%r for n in range(r))
 # basis values 1,n,n2,h; random labels
 return h

def rand_label(H,r,rng):
 c=[rng.randrange(r) for _ in range(4)]
 return tuple((c[0]+c[1]*n+c[2]*n*n+c[3]*H[n])%r for n in range(r))

def search(r,t,iters=200000,seed=1):
 rng=random.Random(seed); best=0; bestdata=None
 for it in range(iters):
  H=make_space(r,rng); L=[rand_label(H,r,rng) for _ in range(t)]
  # dedupe? labels equal don't help; skip duplicates maybe
  if len(set(L))<t: continue
  c=pat_count(L,r)
  if c>best:
   best=c; bestdata=(H,L); print('r',r,'t',t,'best',best,'it',it,flush=True)
   if best==min(r,15): break
 return best,bestdata
if __name__=='__main__':
 for r in [5,7,11,13]:
  t=4 if r>5 else 3
  b,d=search(r,t,300000,1234+r)
  print('RESULT',r,t,b)

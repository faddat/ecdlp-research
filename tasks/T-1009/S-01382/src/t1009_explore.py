import random, math, sys
from itertools import combinations

def pat_count(labels,r):
    # labels: list of tuple values for n=0..r-1
    pats=set()
    for n in range(r):
        vals=[f[n] for f in labels]
        # canonical partition: for each label, index of first equal value
        canon=tuple(next((j for j in range(i) if vals[j]==vals[i]),i) for i in range(len(vals)))
        pats.add(canon)
    return len(pats)

def affine(a,b,r): return tuple((a*n+b)%r for n in range(r))

def random_search(r,t,iters=200000,seed=1):
    rng=random.Random(seed); fs=[affine(a,b,r) for a in range(r) for b in range(r)]
    best=0; bestset=None
    for it in range(iters):
        L=rng.sample(fs,t)
        c=pat_count(L,r)
        if c>best: best=c; bestset=L; 
    return best,bestset

if __name__=='__main__':
  for r in [5,7,11,13]:
   for t in range(2,7):
    b,ls=random_search(r,t,5000,seed=100*r+t)
    print('r',r,'t',t,'best',b,'bound',min(r,t*(t-1)//2+1),'succ',b/r)

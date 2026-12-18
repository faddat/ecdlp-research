import json, random, sys
from explore import add, count
def is_prime(n): return n>1 and all(n%q for q in range(2,int(n**.5)+1))
def pts_of(p,a,b,r):
    pts=[(x,y) for x in range(p) for y in range(p) if (y*y-(x**3+a*x+b))%p==0]
    for P in pts:
        R=None
        for n in range(1,r+1): R=add(R,P,a,p)
        if R is None: return P
def seq_of(p,a,b,r):
    P=pts_of(p,a,b,r); R=None; out=[]
    for n in range(1,(r-1)//2+1):
        R=add(R,P,a,p); out.append((R[0],n))
    return out
def jinv0(a): return a%1==0 and a==0
jobs=[]
J0=[(13,6,7),(7,3,13),(19,2,13),(13,2,19),(43,7,31),(31,3,43)]
for p,b,r in J0:
    jobs.append(dict(kind="j0",p=p,a=0,b=b,r=r))
    # matched control: general curve (a != 0) over the same p, prime order closest to r (ties: smaller order), r' >= 7
    cands=[]
    for a in range(1,p):
        for bb in range(p):
            if (4*a**3+27*bb*bb)%p==0: continue
            n=count(p,a,bb)
            if is_prime(n) and n!=p and n>=7: cands.append((abs(n-r),n,a,bb))
    cands.sort()
    if cands:
        d,n,a,bb=cands[0]; jobs.append(dict(kind="ctrl",p=p,a=a,b=bb,r=n,j0_partner_r=r))
json.dump(jobs,open("jobs.json","w"),indent=1)
for i,j in enumerate(jobs):
    seq=seq_of(j['p'],j['a'],j['b'],j['r'])
    j['h']=len(seq)
    open(f"job{i}.txt","w").write("\n".join("%d %d"%(x,n%j['p']) for x,n in seq)+"\n")
    # random-function baseline: 3 random g on the same x's
    rng=random.Random(1000+i)
    for k in range(3):
        open(f"job{i}_rnd{k}.txt","w").write("\n".join("%d %d"%(x,rng.randrange(j['p'])) for x,n in seq)+"\n")
    print(i,j)
json.dump(jobs,open("jobs.json","w"),indent=1)

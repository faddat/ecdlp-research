import sys, json, math, random, time
import numpy as np
from walk import *
ci=int(sys.argv[1]);K=int(sys.argv[2]);c=json.load(open("curves.json"))[ci];r,lam=c["r"],c["lam"]
B={g:build(r,lam,g) for g in (6,2)}
out=open("res%d.jsonl"%ci,"w")
for s in (8,16,32,64):
    for k in range(K):
        seed=100000*ci+1000*s+k;rng=random.Random(seed);m=rng.sample(range(1,r),s)
        row={"curve":ci,"r":r,"s":s,"k":k,"seed":seed}
        for g in (6,2):
            allreps,idx,rep=B[g];J=succ(allreps,idx,r,m);n=len(allreps)
            pi=stationary(J);l2=lam2_arnoldi(J,pi,seed=seed)
            starts=np.arange(0,n,max(1,n//24))[:24]
            tm=tmix(J,pi,starts)
            cl=collision_len(allreps,rep,r,m,s,200,seed+g)
            tl=[a for a,b in cl];cy=[b for a,b in cl]
            row["g%d"%g]={"n":n,"lam2":l2,"neff":float(1/(pi**2).sum()),"pimax_n":float(pi.max()*n),"tmix":tm,"coll_mean":sum(tl)/len(tl),"coll_med":float(np.median(tl)),"short_cycle_frac":sum(1 for b in cy if b<=6)/len(cy)}
            if g==6:
                # random s-out digraph on the same state count
                R=np.random.default_rng(seed+77).integers(0,n,size=(n,s));pr=stationary(R)
                row["rand"]={"lam2":lam2_arnoldi(R,pr,seed=seed),"tmix":tmix(R,pr,starts)}
                if n<=500 and k<3: row["g6"]["lam2_dense"]=lam2_dense(J)[0]
        out.write(json.dumps(row)+"\n");out.flush()
    print(ci,s,"done",time.strftime("%X"),flush=True)

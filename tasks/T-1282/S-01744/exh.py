import sys, itertools, numpy as np
from q1 import ens
from solver import jrf
r=int(sys.argv[1]); ds=list(map(int,sys.argv[2:]))
allp=[(a,b) for a in range(r) for b in range(r)]
for d in ds:
    best=0;cnt=0;seen={}
    for S in itertools.combinations(allp,d):
        # symmetry: require (0,1)? skip; full enumeration
        v=jrf([x.real/r for x in ens(r,list(S),np.ones(d)/np.sqrt(d))],60)[0]
        cnt+=1
        if v>best+1e-9: best=v;bs=S
    print(r,d,cnt,round(best,6),bs,flush=True)

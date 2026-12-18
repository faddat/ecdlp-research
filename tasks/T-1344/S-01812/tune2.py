import sys
from tune import *
ci=int(sys.argv[1]); L=int(sys.argv[2]); ns=int(sys.argv[3])
jobs=[]
for pat,mrs in ((0,(2,4)),(1,(2,4)),(2,(0.125,0.25,0.5)),(3,(2,))):
    for mr in mrs:
        for dpb in (3,4,5):
            for nw in (16,64):
                jobs.append((pat,mr,dpb,nw))
def f(j):
    pat,mr,dpb,nw=j
    return j, stat(run(ci,pat,L,ns,11,mr,dpb,nw,1.0,1.0))
with ThreadPoolExecutor(8) as ex:
    for j,s in ex.map(f,jobs):
        print(j,"mean %.3f +-%.3f ok %d/%d"%s,flush=True)

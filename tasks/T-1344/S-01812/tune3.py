import sys,time
from tune import *
MR={0:3,1:3,2:0.5,3:3,4:0.5}
jobs=[(ci,L,pat) for ci in (0,2,3) for L in (4,8,12) for pat in (0,1,2,3)]
def f(j):
    ci,L,pat=j; t=time.time()
    rows=run(ci,pat,L,30,5,MR[pat],0,16,1.0,1.0)
    return j,stat(rows),time.time()-t,sum(r['dpb'] for r in rows)/len(rows)
with ThreadPoolExecutor(8) as ex:
    for j,s,t,d in ex.map(f,jobs):
        print(j,"mean %.3f +-%.3f ok %d/%d"%s,"%.1fs dpb %.1f"%(t,d),flush=True)

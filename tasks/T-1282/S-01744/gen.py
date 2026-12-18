import sys, json, numpy as np, random
from q1 import ens
from solver import jrf
def jrf_full(rhos,iters=400):
    r=len(rhos); d=rhos[0].shape[0]
    tot=sum(rhos); w,V=np.linalg.eigh(tot); keep=w>1e-10; Vk=V[:,keep]
    rh=[Vk.T@x@Vk for x in rhos]; m=Vk.shape[1]
    T=sum(rh); wt,Vt=np.linalg.eigh(T); Ti=Vt@np.diag(np.clip(wt,1e-12,None)**-.5)@Vt.T
    E=[Ti@a@Ti for a in rh]
    for _ in range(iters):
        L=sum(a@e for a,e in zip(rh,E)); L=(L+L.T)/2
        wl,Vl=np.linalg.eigh(L); wl=np.clip(wl,1e-9*max(wl.max(),1e-300),None); Li=Vl@np.diag(1/wl)@Vl.T
        N=[Li@a@e@a@Li for a,e in zip(rh,E)]; N=[(x+x.T)/2 for x in N]
        S=sum(N); ws,Vs=np.linalg.eigh(S); ws=np.clip(ws,1e-14,None); Si=Vs@np.diag(ws**-.5)@Vs.T
        E=[Si@x@Si for x in N]
    return [Vk@e@Vk.T for e in E]
def hill(r,d,seed,steps=80):
    rng=random.Random(seed); allp=[(a,b) for a in range(r) for b in range(r)]
    def v(p):
        al=np.ones(d)/np.sqrt(d); return jrf([x/r for x in ens(r,p,al)],50)[0]
    cur=rng.sample(allp,d); cv=v(cur)
    for _ in range(steps):
        i=rng.randrange(d); new=rng.choice([p for p in allp if p not in cur])
        c=cur[:]; c[i]=new; x=v(c)
        if x>=cv: cur,cv=c,x
    return cv,cur
cfg=[]
res=[]
for r in [3,5,7,11,13]:
    for d in [2,4,8,16]:
        if d>r*r: continue
        best=(0,None)
        for s in range(5 if r<=7 else 3):
            v,p=hill(r,d,s,80 if r<=7 else 50)
            if v>best[0]: best=(v,p)
        pts=sorted(best[1]); al=np.ones(d)/np.sqrt(d)
        rh=[ (x/r).real for x in ens(r,pts,al)]
        E=jrf_full(rh)
        val=sum(np.trace(a@e) for a,e in zip(rh,E))
        res.append({"r":r,"d":d,"pts":pts,"value":float(val),"E":[[round(float(x),12) for x in row] for e in E for row in e]})
        print(r,d,float(val),flush=True)
for r in [3,5]:
    pts=[(a,b) for a in range(r) for b in range(r)]; d=len(pts); al=np.ones(d)/np.sqrt(d)
    rh=[(x/r).real for x in ens(r,pts,al)]; E=jrf_full(rh,200)
    val=sum(np.trace(a@e) for a,e in zip(rh,E))
    res.append({"r":r,"d":d,"pts":pts,"value":float(val),"E":[[round(float(x),12) for x in row] for e in E for row in e]}); print(r,d,float(val))
json.dump(res,open("qdata.json","w"))

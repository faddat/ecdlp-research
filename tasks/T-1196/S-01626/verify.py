import math, json
from math import comb
# numeric sanity of the statements proved in LasVegas.lean (the proof itself is the Lean file)
ok=True
for c in range(0,6):
    for T in range(0,40):
        ok &= comb(c,3)+sum(comb(t+c,2) for t in range(T))==comb(T+c,3)   # hockey
# exact optimum of the finite bound vs closed form, for k=1,2,6
res={}
for k in (1,2,6):
    r=10**8; c=2
    best=max(T-(k*(comb(T+c,3)-comb(c,3))+T)/r for T in range(0,40000))
    cl=2*math.sqrt(2)/(3*math.sqrt(k))*math.sqrt(r)-(3+3*c)
    ok&=best>=cl
    res[f"k{k}_const"]=round(2*math.sqrt(2)/(3*math.sqrt(k)),4)
# tail-sum identity on a toy distribution
taus=[0,1,1,2,5,5,5,9]; B=max(taus)
ok&=abs(sum(taus)/len(taus)-sum(sum(1 for x in taus if x>t)/len(taus) for t in range(B)))<1e-12
res["ok"]=bool(ok); print(json.dumps(res))

#!/usr/bin/env python3
import json,math,random,sys
d=json.load(open('out_t1692.json'))
rng=random.Random(20261219)
def boot(x,B=10000):
    n=len(x); m=[]
    for _ in range(B): m.append(sum(x[rng.randrange(n)] for _ in range(n))/n)
    m.sort(); return m[int(.025*B)],m[int(.975*B)]
res={}
for bits,s in sorted(d.items(), key=lambda kv:int(kv[0])):
    res[bits]={}
    for meth in ("standard","lattice","folded"):
        x=s["per_instance"][meth]
        mean=sum(x)/len(x); lo,hi=boot(x)
        res[bits][meth]={"adds_over_sqrtn_mean":round(mean,4),"ci95":[round(lo,4),round(hi,4)],
                         "mem_mean":round(sum(s["memory"][meth])/len(x),1),"n":len(x)}
    st=res[bits]["standard"]["adds_over_sqrtn_mean"]
    res[bits]["ratios"]={m:round(res[bits][m]["adds_over_sqrtn_mean"]/st,4) for m in ("lattice","folded")}
    res[bits]["verification_failures"]=s["verification_failures"]
print(json.dumps(res,indent=1))
json.dump(res,open("analysis_t1692.json","w"),indent=1)

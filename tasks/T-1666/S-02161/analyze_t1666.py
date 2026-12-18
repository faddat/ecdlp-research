#!/usr/bin/env python3
import json,sys,math,random
files=sys.argv[1:-1]; out=sys.argv[-1]
MS=[1,2,4,8,16,32]
data={}   # bits -> m -> list aps
for f in files:
    d=json.load(open(f))
    if d["bits"] in data:
        for m,v in d["res"].items(): data[d["bits"]][int(m)].extend(v)
    else:
        data[d["bits"]]={int(k):list(v) for k,v in d["res"].items()}
    assert d["verif_ok"], f
rng=random.Random(20261219)
def boot_ci(x,B=10000):
    n=len(x); means=[]
    for _ in range(B):
        means.append(sum(x[rng.randrange(n)] for _ in range(n))/n)
    means.sort(); return means[int(0.025*B)], means[int(0.975*B)]
# recover per-session subgroup order r deterministically
import exp_t1666 as exp
rvals={}
for f in files:
    d=json.load(open(f)); rvals[d["bits"]]=[exp.gen_curve(d["bits"],(d["seed0"]+s)*1000003+7)[0].r for s in range(d["nsessions"])]
res_stats={}
for bits,dd in sorted(data.items()):
    res_stats[bits]={}
    for m in MS:
        x=dd[m]
        mean=sum(x)/len(x)
        lo,hi=boot_ci(x)
        res_stats[bits][m]={"mean":mean,"ci":[lo,hi],"n":len(x)}
# speedup factors paired per session
speed={}
for bits,dd in sorted(data.items()):
    speed[bits]={}
    base=dd[1]
    for m in MS[1:]:
        pairs=[base[i]/dd[m][i] for i in range(len(base))]
        mean=sum(pairs)/len(pairs); lo,hi=boot_ci(pairs)
        speed[bits][m]={"mean":mean,"ci":[lo,hi]}
# sqrt(m) law: log-log regression of mean aps vs m, pooled CIs via bootstrap over sessions
slope={}
for bits,dd in sorted(data.items()):
    n=len(dd[1])
    def sl(idx):
        sx=sy=sxx=sxy=0
        for m in MS:
            x=math.log(m); y=math.log(sum(dd[m][i] for i in idx)/len(idx))
            sx+=x; sy+=y; sxx+=x*x; sxy+=x*y
        k=len(MS)
        return (k*sxy-sx*sy)/(k*sxx-sx*sx)
    allidx=list(range(n))
    point=sl(allidx)
    bs=[]
    for _ in range(10000):
        idx=[rng.randrange(n) for _ in range(n)]
        bs.append(sl(idx))
    bs.sort()
    slope[bits]={"slope":point,"ci":[bs[int(0.025*10000)],bs[int(0.975*10000)]]}
# prediction sqrt(pi*r/(2m)) using mean r
pred={}
for bits in res_stats:
    rbar=sum(rvals[bits])/len(rvals[bits])
    pred[bits]={"r_mean":rbar,"per_m":{str(m):math.sqrt(math.pi*rbar/(2*m)) for m in MS},
                "ratio_mean_over_pred":{str(m):res_stats[bits][m]["mean"]/math.sqrt(math.pi*rbar/(2*m)) for m in MS}}
outd={"aps":res_stats,"prediction":pred,"speedup":speed,"slope":slope,"n_sessions":{b:len(data[b][1]) for b in data}}
json.dump(outd,open(out,"w"),indent=1)
print(json.dumps(outd,indent=1))

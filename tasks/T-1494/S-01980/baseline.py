# Random-function baseline: min-t distribution of 400 random target functions on the same x-coordinates (uses ./sp built from sp.c)
import json,random,subprocess,re
jobs=json.load(open("jobs.json")); res={}
for i,j in enumerate(jobs):
    if j['p']>19: continue
    xs=[l.split()[0] for l in open(f"job{i}.txt")]; h=j['h']; Ns=[max(1,int(f*h)) for f in (.25,.5,.75,1.0)]
    rng=random.Random(5000+i); dist=[]
    for k in range(400):
        data="\n".join("%s %d"%(x,rng.randrange(j['p'])) for x in xs)+"\n"
        out=subprocess.run(["./sp",str(j['p']),str(h),str(h)],input=data,capture_output=True,text=True).stdout
        A={}
        for l in out.splitlines():
            m=re.match(r"t=(\d+) A=(\d+)",l)
            if m: A[int(m.group(1))]=int(m.group(2))
        dist.append([next((t for t in sorted(A) if A[t]>=n),h+1) for n in Ns])
    res[i]=dist
json.dump(res,open("rand_dist.json","w"))

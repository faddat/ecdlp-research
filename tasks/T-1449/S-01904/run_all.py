import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
B=512
CUR={b:json.load(open("curves%d.json"%b)) for b in (36,40,44)}
def d0_of(b):
    rs=sorted(c["r"] for c in CUR[b]);return math.ceil(math.log2(2.5*math.sqrt(rs[len(rs)//2])/B))
def schedules(b):
    d0=d0_of(b);S={}
    for d in range(d0-3,d0+3): S["F%d"%(d-d0)]=(0,d,d,1.0)       # fixed d = d0+k
    S["S1"]=(1,d0-2,d0+1,0.4)   # sparser: d0-2, -1, 0, +1 at t = 0, .4, .8, 1.2 sqrt(r)
    S["S2"]=(1,d0-3,d0+1,0.25)  # sparser fast: d0-3..d0+1 at 0,.25,.5,.75,1.0
    S["D1"]=(2,d0+2,d0-1,0.4)   # denser: d0+2, +1, 0, -1 at 0,.4,.8,1.2
    S["D2"]=(2,d0+3,d0-1,0.3)   # denser slow: d0+3..d0-1 at 0,.3,.6,.9,1.2
    S["M"]=(3,d0-4,d0+4,0.0)    # memory-driven thinning
    return S
if __name__=="__main__":
    jobs=[(b,name,i) for b in (36,40,44) for name in schedules(b) for i in range(10)]
    def job(a):
        b,name,i=a;c=CUR[b][i];mode,ds,dl,st=schedules(b)[name]
        seed=1000*b+10*list(schedules(b)).index(name)+i+1
        o=subprocess.run(["./rho3",str(c["p"]),str(c["a"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),"10",str(seed),str(mode),str(ds),str(dl),str(st),str(B)],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        return [dict(json.loads(l),bits=b,sched=name,curve=i) for l in o.stdout.splitlines()]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
    json.dump(res,open("raw.json","w"),separators=(",",":"));print(len(res),all(r["ok"] for r in res))

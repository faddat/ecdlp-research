import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
CUR={b:json.load(open("curves%d.json"%b)) for b in (36,40,44)}
NT={36:20,40:15,44:10}; KS=(10,8,6); CAPS=(0,2,8,32); NJ=64
def dpb(b,k):
    rs=sorted(c["r"] for c in CUR[b]);return int(math.log2(math.sqrt(rs[len(rs)//2])))-k
if __name__=="__main__":
    jobs=[(b,k,cap,i) for b in (44,40,36) for k in KS for cap in CAPS for i in range(20)]
    def job(a):
        b,k,cap,i=a;c=CUR[b][i];seed=1000*b+i+1
        o=subprocess.run(["./rho10",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(NT[b]),str(seed),str(dpb(b,k)),str(NJ),str(cap)],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        return [dict(json.loads(l),bits=b,k=k,cap=cap,db=dpb(b,k),curve=i,inst=t,seed=seed) for t,l in enumerate(o.stdout.splitlines())]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
    json.dump(res,open("raw.json","w"),separators=(",",":"));print(len(res),all(r["ok"] for r in res))

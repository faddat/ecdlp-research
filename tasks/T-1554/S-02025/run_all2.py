# second run: larger samples for the cells that decide the claim (32 bits: s in 3,4,6,full; 44 bits: s in 4,6); same engine, seeds and targets as run_all.py
import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
CUR={b:json.load(open("curves%d.json"%b)) for b in (32,44)}
NT={32:60,44:60}; NJ=64; SEL={32:(3,4,6,0),44:(4,6)}
def dpb(b):
    rs=sorted(c["r"] for c in CUR[b]);return int(math.log2(math.sqrt(rs[len(rs)//2])))-10
if __name__=="__main__":
    jobs=[(b,s,i) for b in (44,32) for s in SEL[b] for i in range(20)]
    def job(a):
        b,s,i=a;c=CUR[b][i];seed=1000*b+i+1
        o=subprocess.run(["./rho11",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),"1","1",str(NT[b]),str(seed),str(dpb(b)),str(NJ),str(s)],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        return [dict(json.loads(l),bits=b,s=s,db=dpb(b),curve=i,inst=t,seed=seed) for t,l in enumerate(o.stdout.splitlines())]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
    json.dump(res,open("raw2.json","w"),separators=(",",":"));print(len(res),sum(r["ok"] for r in res))

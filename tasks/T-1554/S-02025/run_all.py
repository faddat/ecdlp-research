import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
CUR={b:json.load(open("curves%d.json"%b)) for b in (32,36,40,44)}
NT={32:40,36:30,40:25,44:15}; NJ=64
SMALL=(1,2,3,4,5,6); BIG=(8,12,16,20,24,0)    # s = 0 means full-size coefficients; BIG for 40 and 44 bits is taken from the T-1552 run (same engine, seeds and targets)
def dpb(b):
    rs=sorted(c["r"] for c in CUR[b]);return int(math.log2(math.sqrt(rs[len(rs)//2])))-10
if __name__=="__main__":
    jobs=[(b,s,i) for b in (44,40,36,32) for s in (SMALL+BIG if b<40 else SMALL) for i in range(20)]
    def job(a):
        b,s,i=a;c=CUR[b][i];seed=1000*b+i+1
        o=subprocess.run(["./rho11",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),"1","1",str(NT[b]),str(seed),str(dpb(b)),str(NJ),str(s)],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        return [dict(json.loads(l),bits=b,s=s,db=dpb(b),curve=i,inst=t,seed=seed) for t,l in enumerate(o.stdout.splitlines())]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
    json.dump(res,open("raw.json","w"),separators=(",",":"));print(len(res),sum(r["ok"] for r in res))

import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
CUR={b:json.load(open("curves%d.json"%b)) for b in (36,40,44)}
NT={36:60,40:40,44:25}; NJ=256; KS=(10,13); RULES=(0,1,2,3)
def dpb(b,k):
    rs=sorted(c["r"] for c in CUR[b]);return int(math.log2(math.sqrt(rs[len(rs)//2])))-k
if __name__=="__main__":
    jobs=[(b,k,rule,i) for b in (44,40,36) for k in KS for rule in RULES for i in range(20)]
    def job(a):
        b,k,rule,i=a;c=CUR[b][i];seed=1000*b+i+1
        o=subprocess.run(["./rho12",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),"1","1",str(NT[b]),str(seed),str(dpb(b,k)),str(NJ),"0",str(rule)],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        return [dict(json.loads(l),bits=b,k=k,rule=rule,db=dpb(b,k),curve=i,inst=t,seed=seed) for t,l in enumerate(o.stdout.splitlines())]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
    json.dump(res,open("raw.json","w"),separators=(",",":"));print(len(res),sum(r["ok"] for r in res))

import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
CUR={b:json.load(open("curves%d.json"%b)) for b in (44,48)}
NT={44:25,48:15}; NJ=256; RULES=(2,5,6)   # 2: jump index + 1, 5: dedicated escape jump outside the table, 6: hash reseed of the jump index from (x, escape count)
def dpb(b):
    rs=sorted(c["r"] for c in CUR[b]);return int(math.log2(math.sqrt(rs[len(rs)//2])))-10
if __name__=="__main__":
    jobs=[(b,rule,i) for b in (48,44) for rule in RULES for i in range(20)]
    def job(a):
        b,rule,i=a;c=CUR[b][i];seed=1000*b+i+1
        o=subprocess.run(["./rho11n",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT[b]),str(seed),str(dpb(b)),str(NJ),"0",str(rule)],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        return [dict(json.loads(l),bits=b,rule=rule,db=dpb(b),curve=i,inst=t,seed=seed) for t,l in enumerate(o.stdout.splitlines())]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
    json.dump(res,open("raw.json","w"),separators=(",",":"));print(len(res),sum(r["ok"] for r in res))

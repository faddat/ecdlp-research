import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
CUR={(t,b):json.load(open("%s%d.json"%(t,b))) for t in ("pm","generic") for b in (40,44,48)}
NT={40:40,44:25,48:15}; NJ=256
def dpb(t,b):
    rs=sorted(c["r"] for c in CUR[(t,b)]);return int(math.log2(math.sqrt(rs[len(rs)//2])))-10
if __name__=="__main__":
    jobs=[(t,b,i) for b in (48,44,40) for t in ("pm","generic") for i in range(20)]
    def job(a):
        t,b,i=a;c=CUR[(t,b)][i];seed=1000*b+i+1;db=dpb(t,b)
        o=subprocess.run(["./rho13",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT[b]),str(seed),str(db),str(NJ),"0","0"],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        ls=o.stdout.splitlines(); h=json.loads(ls[-1]); rows=[dict(json.loads(l),mod=t,bits=b,db=db,curve=i,inst=k,seed=seed) for k,l in enumerate(ls[:-1])]
        return rows,(t,b,h)
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: out=list(ex.map(job,jobs))
    res=[x for rs,_ in out for x in rs]; hist={}
    for _,(t,b,h) in out:
        e=hist.setdefault("%s,%d"%(t,b),{"low":[0]*256,"high":[0]*256})
        for q in range(256): e["low"][q]+=h["hist_low"][q]; e["high"][q]+=h["hist_high"][q]
    json.dump(res,open("raw.json","w"),separators=(",",":")); json.dump(hist,open("hist.json","w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

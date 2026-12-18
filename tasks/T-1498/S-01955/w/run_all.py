import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
CUR={b:json.load(open("curves%d.json"%b)) for b in (32,36,40)}
NT=20; PS=(4,16,64,256); NK=14
def dlist(b,p):
    rs=sorted(c["r"] for c in CUR[b]);sq=math.sqrt(rs[len(rs)//2]);u=round(math.log2(1.25*sq/p))
    return sorted({max(2,u-k) for k in range(NK)},reverse=True)
if __name__=="__main__":
    jobs=[(b,p,d,i) for b in (40,36,32) for p in PS for d in dlist(b,p) for i in range(5)]
    def job(a):
        b,p,d,i=a;c=CUR[b][i];seed=1000*b+i+1;g=int(math.isqrt(p))
        o=subprocess.run(["./rho8",str(c["p"]),str(c["a"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(NT),str(seed),str(g),str(d),"60"],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        return [dict(json.loads(l),bits=b,p=p,d=d,curve=i,inst=k,seed=seed) for k,l in enumerate(o.stdout.splitlines())]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
    json.dump(res,open("raw.json","w"),separators=(",",":"));print(len(res),all(r["ok"] for r in res))

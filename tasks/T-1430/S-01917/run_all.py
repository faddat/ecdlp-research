import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
CUR={b:json.load(open("curves%d.json"%b)) for b in (40,44,48)}
LS=(4,5,6,8,10,12)
def dpb(b):
    rs=sorted(c["r"] for c in CUR[b]);return int(math.log2(math.sqrt(rs[len(rs)//2])))-10
if __name__=="__main__":
    jobs=[(b,L,neg,i) for b in (48,44,40) for L in LS for neg in (1,0) for i in range(10)]
    def job(a):
        b,L,neg,i=a;c=CUR[b][i];seed=1000*b+10*LS.index(L)+i+1
        o=subprocess.run(["./rho5",str(c["p"]),str(c["a"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),"10",str(seed),str(dpb(b)),str(L),str(neg)],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        return [dict(json.loads(l),bits=b,L=L,neg=neg,curve=i,inst=k,seed=seed) for k,l in enumerate(o.stdout.splitlines())]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
    json.dump(res,open("raw.json","w"),separators=(",",":"));print(len(res),all(r["ok"] for r in res))

import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
CUR={b:json.load(open("curves%d.json"%b)) for b in (40,44,48)}
NT={40:80,44:40,48:20}; JS=(8,20,64,256,1024,4096)
def dpb(b):
    rs=sorted(c["r"] for c in CUR[b]);return int(math.log2(math.sqrt(rs[len(rs)//2])))-10
if __name__=="__main__":
    jobs=[(b,J,i) for b in (48,44,40) for J in JS for i in range(10)]
    def job(a):
        b,J,i=a;c=CUR[b][i];seed=1000*b+i+1
        o=subprocess.run(["./rho9",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT[b]),str(seed),str(dpb(b)),str(J)],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        return [dict(json.loads(l),bits=b,J=J,curve=i,inst=k,seed=seed) for k,l in enumerate(o.stdout.splitlines())]
    with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
    json.dump(res,open("raw.json","w"),separators=(",",":"));print(len(res),all(r["ok"] for r in res))

import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
DB={40:8,44:10,48:12}; NT=12; NJ=64; ARMS=((0,0),(2,0),(4,0),(8,0),(12,0),(0,1))
CUR={b:json.load(open("curves%d.json"%b)) for b in DB}
def job(a):
    (L,BR),b,i=a; c=CUR[b][i]; seed=1000*b+i+1
    o=subprocess.run(["./rho17",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT),str(seed),str(DB[b]),str(NJ),"0","0",str(L),str(BR)],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    return [dict(json.loads(l),L=L,br=BR,bits=b,db=DB[b],curve=i,inst=k,seed=seed) for k,l in enumerate(o.stdout.splitlines())]
if __name__=="__main__":
    jobs=[(arm,b,i) for b in (48,44,40) for arm in ARMS for i in range(20)]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    res=[x for r in out for x in r]; json.dump(res,open("raw.json","w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

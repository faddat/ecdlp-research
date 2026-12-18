import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
DBS=(6,8,10,12,14,16); NT=12; NJ=256
CUR={b:json.load(open("generic%d.json"%b)) for b in (44,48)}
def job(a):
    db,b,i=a; c=CUR[b][i]; seed=1000*b+i+1
    o=subprocess.run(["./rho16",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT),str(seed),str(db),str(NJ),"0","0","1"],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    return [dict(json.loads(l),bits=b,db=db,curve=i,inst=k,seed=seed) for k,l in enumerate(o.stdout.splitlines())]
if __name__=="__main__":
    jobs=[(db,b,i) for b in (48,44) for db in DBS for i in range(20)]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    res=[x for r in out for x in r]; json.dump(res,open("raw.json","w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

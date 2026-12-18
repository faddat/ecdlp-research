import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
DB={40:8,44:10,48:12}; NT=12; JS=(16,64,256,1024)
CUR={b:json.load(open("curves%d.json"%b)) for b in DB}
def job(a):
    J,b,i=a; c=CUR[b][i]; seed=1000*b+i+1
    o=subprocess.run(["./rho15",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT),str(seed),str(DB[b]),str(J),"0","2"],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    return [dict(json.loads(l),J=J,bits=b,db=DB[b],curve=i,inst=k,seed=seed) for k,l in enumerate(o.stdout.splitlines())]
if __name__=="__main__":
    jobs=[(J,b,i) for b in (48,44,40) for J in JS for i in range(20)]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    res=[x for r in out for x in r]; json.dump(res,open("raw.json","w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

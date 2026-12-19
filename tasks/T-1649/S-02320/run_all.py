import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
CUR=json.load(open("curves44.json")); NT=11; DB=8
def job(a):
    exe,J,rule,i=a; c=CUR[i]; seed=1000*44+i+1
    o=subprocess.run(["./"+exe,str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT),str(seed),str(DB),str(J),"0","0","12","0","0",str(rule)],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    return [dict(json.loads(l),walk="neg" if exe=="rho19n" else "g6",J=J,rule=rule,curve=i,inst=k,seed=seed,rr=c["r"]) for k,l in enumerate(o.stdout.splitlines())]
if __name__=="__main__":
    jobs=[(e,J,rule,i) for e in ("rho19n","rho19g") for J in (64,256) for rule in (1,2) for i in range(len(CUR))]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    res=[x for r in out for x in r]; json.dump(res,open("raw.json","w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

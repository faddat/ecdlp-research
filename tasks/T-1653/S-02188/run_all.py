import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
DB=10; NT=12; ARMS=((64,0),(64,1),(64,8),(128,0),(128,1),(128,8))
CUR=json.load(open("curves44.json"))
def job(a):
    (J,PL),i=a; c=CUR[i]; seed=1000*44+i+1
    o=subprocess.run(["./rho18",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT),str(seed),str(DB),str(J),"0","0","12","0",str(PL)],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    return [dict(json.loads(l),J=J,pl=PL,curve=i,inst=k,seed=seed) for k,l in enumerate(o.stdout.splitlines())]
if __name__=="__main__":
    jobs=[(arm,i) for arm in ARMS for i in range(20)]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    res=[x for r in out for x in r]; json.dump(res,open("raw.json","w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

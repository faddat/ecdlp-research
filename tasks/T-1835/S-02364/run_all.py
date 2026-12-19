import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
CUR=json.load(open("curves48.json")); NT=6; DB=12; J=64
ARMS={"random":1,"index1":2,"restart":0}
def job(a):
    arm,i=a; c=CUR[i]; seed=1000*48+i+1
    o=subprocess.run(["./rho26",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT),str(seed),str(DB),str(J),"0","0","4","0","0",str(ARMS[arm])],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    return [dict(json.loads(l),arm=arm,curve=i,inst=k,r=c["r"]) for k,l in enumerate(o.stdout.splitlines())]
if __name__=="__main__":
    jobs=[(a,i) for i in range(len(CUR)) for a in ARMS]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    res=[x for r in out for x in r]; json.dump(res,open("raw.json","w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

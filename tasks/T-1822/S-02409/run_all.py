import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
CUR=json.load(open("curves48.json"))[:8]; NT=25
ARMS={"C":(2,0),"R1":(2,1),"R2":(0,1)}   # (escape rule, restart-at-DP flag)
CELLS=[(db,j) for j in (256,1024) for db in (10,12,14)]
def job(a):
    arm,i,db,J=a; c=CUR[i]; seed=20261822+i
    rule,pol=ARMS[arm]
    o=subprocess.run(["./rho27",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT),str(seed),str(db),str(J),"0","0","4","0","0",str(rule),str(pol)],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    return [dict(json.loads(l),arm=arm,curve=i,inst=k,r=c["r"],db=db,J=J) for k,l in enumerate(o.stdout.splitlines())]
if __name__=="__main__":
    jobs=[(a,i,db,J) for (db,J) in CELLS for i in range(len(CUR)) for a in ARMS]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    res=[x for r in out for x in r]; json.dump(res,open("raw.json","w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

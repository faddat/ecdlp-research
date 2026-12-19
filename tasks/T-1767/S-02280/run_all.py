import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
CELLS=[(256,12),(64,12)]   # (J,DB): x = 2^DB/(2J) = 8 and 32
QS=[0,100,250,500,750,1000]  # permille
NT=12
CUR=json.load(open("curves44.json"))
def job(a):
    (J,db),q,i=a; c=CUR[i]; seed=1000*44+i+1
    o=subprocess.run(["./rho20",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT),str(seed),str(db),str(J),"0","0","4","0","0","3",str(q)],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    res=[];pr=pd=0
    for k,l in enumerate(o.stdout.splitlines()):
        d=json.loads(l); er,ed=d["escr"],d["escd"]; d["escr"]=er-pr; d["escd"]=ed-pd; pr,pd=er,ed
        d.update(J=J,db=db,qpm=q,curve=i,inst=k,seed=seed,r=c["r"]); res.append(d)
    return res
if __name__=="__main__":
    jobs=[(cell,q,i) for cell in CELLS for q in QS for i in range(len(CUR))]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    res=[x for r in out for x in r]; json.dump(res,open("raw.json","w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

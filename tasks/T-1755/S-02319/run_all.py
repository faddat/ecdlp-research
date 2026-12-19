import json,subprocess,sys,os
from concurrent.futures import ThreadPoolExecutor
SIZES={60:5,56:10,52:10,48:10,44:10,40:10}   # targets per curve
CUR={b:json.load(open("curves%d.json"%b)) for b in SIZES}
DB=10; NJ=256
def job(a):
    b,i=a; c=CUR[b][i]; seed=1000*b+i+1
    o=subprocess.run(["./rho21",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(SIZES[b]),str(seed),str(DB),str(NJ),"0","0","4","0","0","1"],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    rows=[dict(json.loads(l),bits=b,curve=i,inst=k,seed=seed,rr=c["r"]) for k,l in enumerate(o.stdout.splitlines())]
    with open("raw.jsonl","a") as f:
        for r in rows: f.write(json.dumps(r,separators=(",",":"))+"\n")
    return len(rows)
if __name__=="__main__":
    jobs=[(b,i) for b in (60,56,52,48,44,40) for i in range(len(CUR[b]))]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: print(sum(ex.map(job,jobs)))

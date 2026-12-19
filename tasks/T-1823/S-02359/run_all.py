import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
CUR=json.load(open("curves40.json")); NT=13; NJ=64
RULES={"R":(1,0),"I":(2,0),"D1":(4,128),"D2":(4,256)}
def job(a):
    name,DB,i=a; c=CUR[i]; seed=1000*40+i+1; rule,T=RULES[name]
    o=subprocess.run(["./rho25",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT),str(seed),str(DB),str(NJ),"0","0","12","0","0",str(rule),"0",str(T)],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    return [dict(json.loads(l),rule=name,DB=DB,curve=i,inst=k,r=c["r"]) for k,l in enumerate(o.stdout.splitlines())]
if __name__=="__main__":
    jobs=[(n,DB,i) for DB in (9,10,12) for n in RULES for i in range(len(CUR))]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    res=[x for r in out for x in r]; json.dump(res,open("raw.json","w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

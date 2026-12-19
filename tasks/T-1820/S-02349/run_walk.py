import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
NT=200
def job(a):
    b,J,DB,arm=a; c=json.load(open("curves%d.json"%b))[0]; seed=5000+b
    args=["./rho24",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT),str(seed),str(DB),str(J),"0","1","0" if arm=="redirect" else "12","0","0","0","e%d_jumps.txt"%b]
    if arm=="redirect": args.append("e%d_trap_J%d_DB%d.txt"%(b,J,DB))
    o=subprocess.run(args,capture_output=True,text=True)
    assert not o.stderr,o.stderr
    return [dict(json.loads(l),arm=arm,bits=b,J=J,DB=DB,inst=k,r=c["r"]) for k,l in enumerate(o.stdout.splitlines())]
if __name__=="__main__":
    bl=[int(x) for x in sys.argv[2].split(",")]
    jobs=[(b,J,DB,arm) for b in bl for J in (16,64,256) for DB in (6,8,10) for arm in ("redirect","window")]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    res=[x for r in out for x in r]; json.dump(res,open(sys.argv[3],"w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

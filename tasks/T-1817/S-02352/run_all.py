import json,subprocess,sys,math
from concurrent.futures import ThreadPoolExecutor
NT=int(sys.argv[4]);NC={24:20,28:20,32:20,36:20,40:20,44:16}
def job(a):
    exe,bits,i=a; c=json.load(open("curves%d.json"%bits))[i]; seed=1000*bits+i+1
    r=c["r"]; J=math.ceil(0.5*r**0.25); DB=max(2,round(math.log2(math.sqrt(r)/4)))
    o=subprocess.run(["./"+exe,str(c["p"]),str(c["b"]),str(r),str(c["P"][0]),str(c["P"][1]),str(c["beta"]),str(c["lam"]),str(NT),str(seed),str(DB),str(J),"0","0","12","0","0","0"],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    return [dict(json.loads(l),fold=exe[-2:],bits=bits,curve=i,inst=k,J=J,DB=DB,r=r) for k,l in enumerate(o.stdout.splitlines())]
if __name__=="__main__":
    bl=[int(x) for x in sys.argv[2].split(",")]
    jobs=[(e,b,i) for b in bl for e in ("rho23g3","rho23g6") for i in range(NC[b])]
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: out=list(ex.map(job,jobs))
    res=[x for r in out for x in r]; json.dump(res,open(sys.argv[3],"w"),separators=(",",":")); print(len(res),sum(r["ok"] for r in res))

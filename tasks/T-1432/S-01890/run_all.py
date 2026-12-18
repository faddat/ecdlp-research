import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
DS={44:list(range(8,17)),48:list(range(10,19))}
jobs=[(b,d,i) for b in (44,48) for d in DS[b] for i in range(10)]
def job(a):
    b,d,i=a;c=json.load(open("curves%d.json"%b))[i]
    o=subprocess.run(["./rho2",str(c["p"]),str(c["a"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),"10",str(10000*b+100*d+i+1),str(d)],capture_output=True,text=True)
    assert not o.stderr,o.stderr
    return [dict(json.loads(l),bits=b,d=d,curve=i) for l in o.stdout.splitlines()]
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 8) as ex: res=[x for rs in ex.map(job,jobs) for x in rs]
json.dump(res,open("raw.json","w"));print(len(res),all(r["ok"] for r in res))

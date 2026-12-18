import json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
DB={28:4,32:5,36:6};Q=0.1
cells=[(b,f,pol) for b in (28,32,36) for f in (0.0,0.1,0.25,0.5) for pol in (0,1,2)]
def job(args):
    b,f,pol=args;cs=json.load(open("curves%d.json"%b));rows=[]
    for i,c in enumerate(cs):
        seed=1000000*b+10000*int(f*100)+100*pol+i+1
        o=subprocess.run(["./byz",str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),"10",str(seed),str(DB[b]),str(f),str(pol),str(Q)],capture_output=True,text=True)
        assert not o.stderr,o.stderr
        for l in o.stdout.splitlines():
            d=json.loads(l);d.update({"bits":b,"f":f,"policy":pol,"dpbits":DB[b],"q":Q,"seed":seed});rows.append(d)
    return rows
with ThreadPoolExecutor(8) as ex: res=list(ex.map(job,cells))
json.dump([r for rs in res for r in rs],open("raw.json","w"))
print(sum(len(r) for r in res))

import json,subprocess,sys
DBS=(3,4,5) if len(sys.argv)>1 else (6,8,10,12)
OUT='raw_ext.json' if len(sys.argv)>1 else 'raw.json'
from concurrent.futures import ThreadPoolExecutor
cur={b:json.load(open("curves%d.json"%b)) for b in (36,40)}
jobs=[]
for b in (36,40):
    for T in (16,64,256):
        for db in DBS:
            for ci in (0,1):
                jobs.append((b,T,db,ci,100000*b+1000*T+10*db+ci+1))
def run(j):
    b,T,db,ci,seed=j;c=cur[b][ci]
    o=subprocess.run(["./mt2",str(c["p"]),str(c["a"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(T),"25",str(seed),str(db)],capture_output=True,text=True)
    if o.returncode: print("FAIL",j,o.stderr,flush=True)
    res=[]
    for n,l in enumerate(o.stdout.strip().splitlines()):
        d=json.loads(l);d.update(bits=b,T=T,dpb=db,curve=ci,inst=n);res.append(d)
    print("done",j,len(res),flush=True);return res
with ThreadPoolExecutor(4 if len(sys.argv)>1 else 6) as ex: out=[r for rs in ex.map(run,jobs) for r in rs]
json.dump(out,open(OUT,'w'),separators=(",",":"))
print(len(out),all(r["ok"] for r in out))

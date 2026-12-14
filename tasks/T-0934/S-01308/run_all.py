import json, subprocess, os, sys
from concurrent.futures import ThreadPoolExecutor
curves=json.load(open("curves.json"))
RULES=["none","2cycle","hist4","hist8","look4","s128_2cycle","s256_2cycle"]
os.makedirs("raw",exist_ok=True)
def job(args):
    bits,ci,rule=args
    c=curves[bits][ci]
    inp="%d %d %d %d %d %d %d\n"%(c['p'],c['a'],c['b'],c['r'],*c['P'],len(c['targets']))+"".join("%d %d\n"%tuple(t['Q']) for t in c['targets'])
    out=subprocess.run(["./engine",str(rule),str(934+ci)],input=inp,capture_output=True,text=True).stdout
    rows=[tuple(map(int,l.split())) for l in out.strip().splitlines()]
    return (bits,ci,rule,rows)
jobs=[(b,ci,r) for b in ("36","32","28") for ci in range(4) for r in range(7)]
res={}
with ThreadPoolExecutor(10) as ex:
    for bits,ci,rule,rows in ex.map(job,jobs):
        res["%s,%d,%d"%(bits,ci,rule)]=rows
        print(bits,ci,RULES[rule],len(rows),flush=True)
json.dump(res,open("raw/engine_out.json","w"))

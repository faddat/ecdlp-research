import json
from multiprocessing import Pool
import campaign as C
curves=json.load(open("curves.json")); jobs=[]
for ci in range(len(curves)):
    for d in (0.04,0.06,0.08):
        for t in range(5): jobs.append((ci,d,1,5,t))
    for d in (0.06,0.08,0.10):
        for t in range(3): jobs.append((ci,d,2,8,t))
jobs.sort(key=lambda j:-j[2])
def work(j):
    ci,d,m,n,t=j; r=C.run(curves[ci],d,m,n,t,1); r["curve"]=ci; return r
if __name__=="__main__":
    with Pool(9) as pool, open("campaign_ctl.jsonl","w") as f:
        for r in pool.imap_unordered(work,jobs): f.write(json.dumps(r,separators=(",",":"))+"\n"); f.flush()

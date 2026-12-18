import json, sys
from multiprocessing import Pool
import campaign as C
curves=json.load(open("curves.json"))
jobs=[]
DELTAS=(0.12,0.16,0.20,0.25,0.30,0.35)
for ci in range(len(curves)):
    for d in DELTAS:
        for t in range(5): jobs.append((ci,d,1,5,t))
        for t in range(3): jobs.append((ci,d,2,8,t))
for ci in (2,4,6):
    for d in DELTAS: jobs.append((ci,d,3,10,0))
# longest first
jobs.sort(key=lambda j:-j[2])
def work(j):
    ci,d,m,n,t=j
    r=C.run(curves[ci],d,m,n,t,1); r["curve"]=ci
    return r
if __name__=="__main__":
    with Pool(9) as pool, open("campaign.jsonl","w") as f:
        for r in pool.imap_unordered(work,jobs):
            f.write(json.dumps(r,separators=(",",":"))+"\n"); f.flush()

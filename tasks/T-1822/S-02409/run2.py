import json,sys
import run_all as R
from concurrent.futures import ThreadPoolExecutor
jobs=[("C",i,db,1024) for db in (10,12,14) for i in range(8)]
with ThreadPoolExecutor(10) as ex: out=list(ex.map(R.job,jobs))
new=[x for r in out for x in r]
old=[x for x in json.load(open("raw1.json")) if not(x["arm"]=="C" and x["J"]==1024)]
json.dump(old+new,open("raw.json","w"),separators=(",",":")); print(len(old+new),sum(x["ok"] for x in old+new))

import subprocess,json,time,sys
from concurrent.futures import ThreadPoolExecutor
jobs=[(r,T,f,s) for s in (1,0) for r in (5,7,11,13) for T in (1,2,3,4) for f in (0,1,2)]
def run(j):
    r,T,f,s=j; t=time.time()
    out=subprocess.run(['./fa',str(r),str(T),str(f),str(s),'1'],capture_output=True,text=True)
    d=json.loads(out.stdout); d['sec']=round(time.time()-t,1); return d
res=[]
with ThreadPoolExecutor(6) as ex:
    for d in ex.map(run,jobs):
        res.append(d); print(d['r'],d['T'],d['f'],d['signed'],'K',d['K'],'cnt',d['count_K_sets'],'nodes',d['nodes'],d['sec'],'s',len(json.dumps(d['tree'])),flush=True)
json.dump(res,open('fa_results.json','w'))

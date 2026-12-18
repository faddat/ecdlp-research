import json,subprocess,sys,time
from concurrent.futures import ThreadPoolExecutor
cs=json.load(open('curves.json'))
MR={0:3,1:3,2:0.5,3:3,4:0.5}
PARAMS=dict(nwalk=16,ft=1.0,fw=1.0,escape=1,lenf=40,gamma=0,dpb=0,ns=60)
def cell_args(ci,L,pat):
    c=cs[ci]
    seed=1000*ci+100*L+pat+1
    return [c['p'],c['b'],c['r'],c['P'][0],c['P'][1],c['omega'],c['lam'],pat,L,PARAMS['ns'],seed,MR[pat],PARAMS['dpb'],PARAMS['nwalk'],PARAMS['ft'],PARAMS['fw'],PARAMS['escape'],PARAMS['lenf'],PARAMS['gamma']]
def f(j):
    ci,L,pat=j
    t=time.time()
    out=subprocess.run(['./glv']+[str(x) for x in cell_args(ci,L,pat)],capture_output=True,text=True)
    rows=[json.loads(l) for l in out.stdout.splitlines() if l.strip()]
    for r in rows: r['ci']=ci
    return j,rows,time.time()-t,out.stderr
if __name__=="__main__":
    jobs=[(ci,L,pat) for ci in range(4) for L in (4,8,12) for pat in range(5)]
    jobs.sort(key=lambda j:-(j[0]*10+(12-j[1])))
    allrows=[]
    with ThreadPoolExecutor(8) as ex:
        for j,rows,t,err in ex.map(f,jobs):
            ok=sum(r['ok'] for r in rows)
            print(j,len(rows),ok,"%.1fs"%t,err[:80],flush=True)
            allrows+=rows
    json.dump(dict(params=PARAMS,mr=MR,rows=allrows),open('raw.json','w'))
    print("total",len(allrows),"ok",sum(r['ok'] for r in allrows))

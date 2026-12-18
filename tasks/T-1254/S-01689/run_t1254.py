#!/usr/bin/env python3
import json, subprocess, math, statistics as st, random, time
D=json.load(open('t1254_curves.json'))
out={}; t0=time.time()
for k in ('24','28','32'):
    rows=[]; curves=[]
    for i,c in enumerate(D[k]):
        seed=1254000+int(k)*1000+i
        p=subprocess.run(['./class_walk',str(c['r']),str(c['lam']),str(seed),'20'],capture_output=True,text=True,check=True)
        R=json.loads(p.stdout)
        curves.append({'curve_idx':i,'bits':int(k),'p':c['p'],'r':c['r'],'b':c['b'],'t':c['t'],'bclass':c['bclass'],'seed':seed,
                       'records':R['records']})
        rows+=R['records']
    out[k]={'curves':curves}
    print('done',k,len(curves),len(rows),'sec',round(time.time()-t0,1))
json.dump(out,open('t1254_raw_results.json','w'))
print('saved raw',round(time.time()-t0,1))

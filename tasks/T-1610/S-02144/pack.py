# pack.py: merge out/*.txt into data.b64 (zlib+base64 JSON) with curves, instances and per-run records
import json, glob, zlib, base64, collections
inst=json.load(open('instances.json'))
curves=[]; cmap={}
for i,d in enumerate(inst):
    key=(d['bits'],d['p'],d['a'],d['b'],d['r'],tuple(d['P']))
    if key not in cmap:
        cmap[key]=len(curves); curves.append(dict(bits=d['bits'],p=d['p'],a=d['a'],b=d['b'],r=d['r'],P=d['P']))
instances=[[i,cmap[(d['bits'],d['p'],d['a'],d['b'],d['r'],tuple(d['P']))],d['Q'][0],d['Q'][1]] for i,d in enumerate(inst)]
runs=[]
for fn in sorted(glob.glob('out/e*_v*_*.txt')):
    base=fn.split('/')[-1][:-4].split('_'); esc=int(base[0][1:]); rule=int(base[1][1:])
    for line in open(fn):
        t=line.split()
        if len(t)!=35: continue
        idx=int(t[0]); db=int(t[3]); adds=int(t[5]); esc_n=int(t[6]); capc=int(t[7]); dp=int(t[8]); found=int(t[11])
        ev=[int(x) for x in t[12:15]]   # lags 2,3,4
        cl=[int(x) for x in t[27:31]]; dpc=[int(x) for x in t[31:33]]; useless=int(t[33]); postu=int(t[34])
        runs.append([esc,rule,idx,found,db,adds,esc_n,capc,dp]+cl+dpc+[useless,postu]+ev)
runs.sort()
hdr=['esc','rule','idx','k','db','adds','escapes','capped_events','dp','cls0','cls1','cls2','cls3','dp0','dp1','useless','post_useless','lag2','lag3','lag4']
json.dump(dict(header=hdr,curves=curves,instances=instances,runs=runs),open('data.json','w'),separators=(',',':'))
b=base64.b64encode(zlib.compress(open('data.json','rb').read(),9))
open('data.b64','wb').write(b); print(len(runs),'runs',len(b),'bytes')

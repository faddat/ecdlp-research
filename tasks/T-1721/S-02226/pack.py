# pack.py: merge out/a*_J*_*.txt (rho13 rows, three detector arms) with instances.json into data.b64
import json, glob, zlib, base64, re
inst=json.load(open('instances.json')); curves=[]; cmap={}; insts=[]
for i,d in enumerate(inst):
    key=(d['p'],d['a'],d['b'],d['r'],tuple(d['P']))
    if key not in cmap: cmap[key]=len(curves); curves.append(dict(p=d['p'],a=d['a'],b=d['b'],r=d['r'],P=d['P']))
    insts.append([i,cmap[key],d['Q'][0],d['Q'][1],d['k']])
runs=[]
for fn in sorted(glob.glob('out/a*_J*_*.txt')):
    arm=int(re.search(r'/a(\d)_',fn).group(1))
    for line in open(fn):
        t=line.split()
        if len(t)!=42: continue
        # idx njl lw db r adds escapes capped dp badcoll secs found ev2..ev16 sup2..sup16
        runs.append([arm,int(t[0]),1<<int(t[1]),int(t[3]),int(t[5]),int(t[6]),int(t[7]),int(t[8]),int(t[11])]+[int(x) for x in t[12:27]]+[int(x) for x in t[27:42]])
runs.sort()
hdr=['arm','idx','J','db','adds','escapes','capped','dp','k']+['lag%d'%g for g in range(2,17)]+['sup%d'%g for g in range(2,17)]
json.dump(dict(header=hdr,curves=curves,instances=insts,runs=runs),open('data.json','w'),separators=(',',':'))
b=base64.b64encode(zlib.compress(open('data.json','rb').read(),9)); open('data.b64','wb').write(b); print(len(runs),len(b))

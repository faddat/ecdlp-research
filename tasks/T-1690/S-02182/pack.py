# pack.py: merge out/v*.txt rows (rho18) with instances.json into data.b64 (zlib+base64 JSON): curves, instances, runs
import json, glob, zlib, base64
inst=json.load(open('instances.json')); curves=[]; cmap={}; insts=[]
for i,d in enumerate(inst):
    key=(d['p'],d['b'],d['r'],tuple(d['P']),d['beta'],d['lam'])
    if key not in cmap: cmap[key]=len(curves); curves.append(dict(p=d['p'],b=d['b'],r=d['r'],P=d['P'],beta=d['beta'],lam=d['lam']))
    insts.append([i,cmap[key],d['Q'][0],d['Q'][1],d['k']])
runs=[]
for fn in sorted(glob.glob('out/v*_J*_e*_*.txt')):
    for line in open(fn):
        t=line.split()
        if len(t)!=24: continue
        # idx var J esc DB r adds escapes reseeds dp badcoll secs found ev2..ev12
        runs.append([int(t[1]),int(t[2]),int(t[3]),int(t[0]),int(t[12]),int(t[4]),int(t[6]),int(t[7]),int(t[8]),int(t[9]),int(t[13]),int(t[14]),int(t[15])])
runs.sort()
hdr=['var','J','esc','idx','k','db','adds','escapes','reseeds','dp','lag2','lag3','lag4']
json.dump(dict(header=hdr,curves=curves,instances=insts,runs=runs),open('data.json','w'),separators=(',',':'))
b=base64.b64encode(zlib.compress(open('data.json','rb').read(),9)); open('data.b64','wb').write(b); print(len(runs),len(b))

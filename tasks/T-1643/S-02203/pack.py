# pack.py: merge out/j*.txt (rho13 rows) with the 44-bit instances into data.b64
import json, glob, zlib, base64
inst=json.load(open('instances.json'))[200:400]
curves=[]; cmap={}; insts=[]
for i,d in enumerate(inst):
    key=(d['p'],d['a'],d['b'],d['r'],tuple(d['P']))
    if key not in cmap: cmap[key]=len(curves); curves.append(dict(p=d['p'],a=d['a'],b=d['b'],r=d['r'],P=d['P']))
    insts.append([200+i,cmap[key],d['Q'][0],d['Q'][1],d['k']])
runs=[]
for fn in sorted(glob.glob('out/j*_*.txt'))+sorted(glob.glob('out/cj*_*.txt')):
    clr=1 if '/cj' in fn else 0
    for line in open(fn):
        t=line.split()
        if len(t)!=27: continue
        runs.append([int(t[0]),int(t[1]),int(t[3]),int(t[5]),int(t[6]),int(t[7]),int(t[8]),int(t[11])]+[int(x) for x in t[12:27]]+[clr])
runs.sort(key=lambda r:(r[-1],r[1],r[0]))
hdr=['idx','njl','db','adds','escapes','capped','dp','k']+['lag%d'%g for g in range(2,17)]+['clr']
json.dump(dict(header=hdr,curves=curves,instances=insts,runs=runs),open('data.json','w'),separators=(',',':'))
b=base64.b64encode(zlib.compress(open('data.json','rb').read(),9)); open('data.b64','wb').write(b); print(len(runs),len(b))

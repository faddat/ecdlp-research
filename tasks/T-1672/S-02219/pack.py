# pack.py: merge negation rows (rho13, out/n_*.txt, instances.json) and order-6 rows (rho18, o6/out/o6_*.txt, o6/instances.json) into data.b64
import json, glob, zlib, base64
def curves_insts(path,keyf,mk):
    inst=json.load(open(path)); curves=[]; cmap={}; insts=[]
    for i,d in enumerate(inst):
        key=keyf(d)
        if key not in cmap: cmap[key]=len(curves); curves.append(mk(d))
        insts.append([i,cmap[key],d['Q'][0],d['Q'][1],d['k']])
    return curves,insts
nc,ni=curves_insts('instances.json',lambda d:(d['p'],d['a'],d['b'],d['r'],tuple(d['P'])),lambda d:dict(p=d['p'],a=d['a'],b=d['b'],r=d['r'],P=d['P']))
oc,oi=curves_insts('o6/instances.json',lambda d:(d['p'],d['b'],d['r'],tuple(d['P']),d['beta'],d['lam']),lambda d:dict(p=d['p'],b=d['b'],r=d['r'],P=d['P'],beta=d['beta'],lam=d['lam']))
neg=[]; o6=[]
for fn in sorted(glob.glob('out/n_*.txt')):
    for l in open(fn):
        t=l.split()
        if len(t)!=27: continue
        # idx njl lw db r adds escapes capped dp badcoll secs found ev2..ev16
        neg.append([int(t[0]),1<<int(t[1]),int(t[3]),int(t[5]),int(t[6]),int(t[7]),int(t[8]),int(t[11])]+[int(x) for x in t[12:16]])
for fn in sorted(glob.glob('o6/out/o6_*.txt')):
    for l in open(fn):
        t=l.split()
        if len(t)!=24: continue
        # idx var J esc DB r adds escapes reseeds dp badcoll secs found ev2..ev12
        o6.append([int(t[0]),int(t[2]),int(t[4]),int(t[6]),int(t[7]),int(t[8]),int(t[9]),int(t[12])]+[int(x) for x in t[13:17]])
neg.sort(key=lambda r:(r[1],r[2],r[0])); o6.sort(key=lambda r:(r[1],r[2],r[0]))
hdr=['idx','J','db','adds','escapes','capped','dp','k','lag2','lag3','lag4','lag5']
json.dump(dict(header=hdr,neg=dict(curves=nc,instances=ni,runs=neg),o6=dict(curves=oc,instances=oi,runs=o6)),open('data.json','w'),separators=(',',':'))
b=base64.b64encode(zlib.compress(open('data.json','rb').read(),9)); open('data.b64','wb').write(b); print(len(neg),len(o6),len(b))

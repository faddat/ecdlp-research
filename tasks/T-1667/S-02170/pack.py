# pack.py: merge out/m*.txt (rho17 rows) with sessions.json into data.b64 (zlib+base64 JSON)
import json, glob, zlib, base64
S=json.load(open('sessions.json'))
sess=[[d['bits'],d['curve'],d['p'],d['a'],d['b'],d['r'],d['P'],d['Qs'],d['ks']] for d in S]
runs=[]
for fn in sorted(glob.glob('out/m*_*.txt')):
    for line in open(fn):
        t=line.split()
        if len(t)<18: continue
        m=int(t[1]); runs.append([int(t[0]),m,int(t[3]),int(t[4])]+[int(x) for x in t[5:17]]+[float(t[17])]+[int(x) for x in t[18:]])
runs.sort(key=lambda r:(r[1],r[0]))
hdr=['sid','m','db','verified','adds','dp','entries','useless','wasted','p_within','p_merge','p_xsolve','restarts','wasted_solved','wasted_samecomp','done','secs','t_first','t_half','t_last','ks...']
json.dump(dict(header=hdr,sessions=sess,runs=runs),open('data.json','w'),separators=(',',':'))
b=base64.b64encode(zlib.compress(open('data.json','rb').read(),9)); open('data.b64','wb').write(b); print(len(runs),len(b))

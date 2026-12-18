import json, glob, gzip
inst=json.load(open("instances.json")); curves=[]; cidx={}; rows=[]
for d in inst:
    key=(d['p'],d['b'],d['r'],tuple(d['P']),d['beta'],d['lam'])
    if key not in cidx:
        cidx[key]=len(curves); curves.append(dict(bits=d['bits'],p=d['p'],b=d['b'],r=d['r'],P=d['P'],beta=d['beta'],lam=d['lam']))
    rows.append([cidx[key],d['k']])
json.dump(dict(curves=curves,inst=rows),open("inst_min.json","w"),separators=(',',':'))
out=[]
for fn in sorted(glob.glob("results/res_*.txt")):
    for l in open(fn):
        t=l.split(); out.append(" ".join([t[0],t[1],t[2],t[3],t[6],t[7],t[8],"%.4f"%float(t[11]),t[12]]))
with gzip.open("results.txt.gz (stored as results.b64)","wt",compresslevel=9) as g: g.write("\n".join(out)+"\n")
print(len(curves),len(rows),len(out))

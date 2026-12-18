import json,gzip,base64,glob,re
inst=json.load(open("instances.json"))
SEL=list(range(0,200))+list(range(250,450))+list(range(500,700))
rows={}; cens=0
for fn in sorted(glob.glob("out/res_j*_*.txt")):
    nj=int(re.match(r"out/res_j(\d+)_",fn).group(1))
    for l in open(fn):
        t=l.split()
        if len(t)<16: continue
        idx=int(t[0]); found=int(t[12]); ok=1 if found>=0 else 0
        if ok: assert found==inst[idx]["k"]
        else: cens+=1
        rows[(nj,idx)]="%s %s %s %s %s %d"%(t[6],t[13],t[14],t[15],t[8],ok)
lines=[]
for nj in (4,6,8,10):
    for i in SEL:
        if (nj,i) in rows: lines.append("%d %d %s"%(nj,i,rows[(nj,i)]))
raw="\n".join(lines).encode(); z=gzip.compress(raw,9); b=base64.b64encode(z); open("data.b64","w").write(b.decode()); print(len(lines),"censored",cens,len(raw),len(z),len(b))
cid={}; curves=[]; il=[]
for i in SEL:
    d=inst[i]; key=(d["p"],d["a"],d["b"],d["r"],tuple(d["P"]))
    if key not in cid: cid[key]=len(curves); curves.append(key)
    il.append("%d %d\n"%(cid[key],d["k"]))
open("curves.txt","w").write("".join("%d %d %d %d %d %d %d\n"%(i,p,a,b,r,P[0],P[1]) for i,(p,a,b,r,P) in enumerate(curves)))
open("inst.txt","w").write("".join(il)); print(len(curves),len(il))

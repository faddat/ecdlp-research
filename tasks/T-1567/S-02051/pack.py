import json,gzip,base64,glob,re
inst=json.load(open("instances.json"))
rows={}; cens=0
for fn in sorted(glob.glob("out/res_s*_*.txt")):
    sb=int(re.match(r"out/res_s(\d+)_",fn).group(1))
    for l in open(fn):
        t=l.split()
        if len(t)<25: continue
        idx=int(t[0]); found=int(t[12]); ok=1 if found>=0 else 0
        if ok: assert found==inst[idx]["k"]
        else: cens+=1
        rows[(sb,idx)]="%s %s %s %d"%(t[6],t[7],t[24],ok)
order=[8,12,16,20,24,0]; lines=[]
have=sorted({i for (_,i) in rows})
for sb in order:
    for i in range(1800):
        if (sb,i) in rows: lines.append("%d %d %s"%(sb,i,rows[(sb,i)]))
raw="\n".join(lines).encode(); z=gzip.compress(raw,9); b=base64.b64encode(z); open("data.b64","w").write(b.decode()); print(len(lines),"censored",cens,len(raw),len(z),len(b))
cid={}; curves=[]; il=[]
for d in inst:
    key=(d["p"],d["b"],d["r"],tuple(d["P"]),d["beta"],d["lam"])
    if key not in cid: cid[key]=len(curves); curves.append(key)
    il.append("%d %d\n"%(cid[key],d["k"]))
open("curves.txt","w").write("".join("%d %d %d %d %d %d %d %d\n"%(i,p,b_,r,P[0],P[1],be,la) for i,(p,b_,r,P,be,la) in enumerate(curves)))
open("inst.txt","w").write("".join(il)); print(len(curves))

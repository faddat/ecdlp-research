import json,gzip,base64,glob,re,sys
inst=json.load(open("../T-1485/instances.json"))
def mul_chk(): pass
rows={}; censored=0
for fn in sorted(glob.glob("out/res_*.txt")):
    m=re.match(r"out/res_j(\d+)_L(\d+)_",fn); nj=int(m.group(1)); L=int(m.group(2))
    for l in open(fn):
        t=l.split()
        if len(t)<24: continue
        idx=int(t[0]); found=int(t[12]); ok=1 if found>=0 else 0
        if ok: assert found==inst[idx]["k"],(fn,idx)
        else: censored+=1
        rows[(nj,L,idx)]="%d %d %d %s %s %s %s %d %d %s"%(nj,L,idx,t[6],t[7],t[8],t[9],round(float(t[11])*1000),ok," ".join(t[13:24]))
keys=sorted(rows); lines=[rows[k] for k in keys]
raw="\n".join(lines).encode(); z=gzip.compress(raw,9); b=base64.b64encode(z); open("data.b64","w").write(b.decode())
print(len(lines),"rows censored",censored,len(raw),len(z),len(b))
cid={}; curves=[]; il=[]
for d in inst:
    key=(d["p"],d["b"],d["r"],tuple(d["P"]),d["beta"],d["lam"])
    if key not in cid: cid[key]=len(curves); curves.append(key)
    il.append("%d %d\n"%(cid[key],d["k"]))
open("curves.txt","w").write("".join("%d %d %d %d %d %d %d %d\n"%(i,p,b_,r,P[0],P[1],be,la) for i,(p,b_,r,P,be,la) in enumerate(curves)))
open("inst.txt","w").write("".join(il)); print(len(curves))

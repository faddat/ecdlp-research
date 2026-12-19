import json,glob,gzip,base64
inst=json.load(open("instances.json"))
SEL=list(range(0,200))+list(range(250,450))+list(range(500,700))
rows={}
for fn in sorted(glob.glob("out/r_*_*.txt")):
    for l in open(fn):
        t=l.split()
        if len(t)<28: continue
        idx=int(t[0]); nj=int(t[1]); found=int(t[11]); ok=1 if found>=0 else 0
        if ok: assert found==inst[idx]["k"]
        rows[(nj,idx)]="%d %d %s %s %s %d %s %s %s %d"%(nj,idx,t[5],t[6],t[7],ok,t[13],t[14],t[15],found)
lines=[rows[(nj,i)] for nj in (4,6,8,10) for i in SEL if (nj,i) in rows]
raw="\n".join(lines).encode(); z=gzip.compress(raw,9); b=base64.b64encode(z); open("data.b64","w").write(b.decode()); print(len(lines),len(raw),len(b))

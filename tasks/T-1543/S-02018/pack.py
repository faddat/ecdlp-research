import json,gzip,base64,sys
inst=json.load(open("instances.json"))
ks={i:d["k"] for i,d in enumerate(inst)}
# curves
cid={}; curves=[]
for d in inst:
    key=(d["p"],d["a"],d["b"],d["r"],tuple(d["P"]))
    if key not in cid: cid[key]=len(curves); curves.append(key)
with open("curves.txt","w") as f:
    for i,(p,a,b,r,P) in enumerate(curves): f.write("%d %d %d %d %d %d %d\n"%(i,p,a,b,r,P[0],P[1]))
with open("inst.txt","w") as f:
    for i,d in enumerate(inst): f.write("%d %d %d %d\n"%(i,cid[(d["p"],d["a"],d["b"],d["r"],tuple(d["P"]))],d["Q"][0],d["k"]))
lines=[]; bad=0
for mode in "AB":
    for rule in range(4):
        for l in open("res_%d_%s.txt"%(rule,mode)):
            t=l.split(); idx=int(t[0]); found=int(t[13])
            if found!=ks[idx]: bad+=1
            lines.append("%s%d %d %s %s %s %s %s %s"%(mode,rule,idx,t[6],t[7],t[8],t[9],t[10],t[12]))
print("rows",len(lines),"found!=k",bad)
raw="\n".join(lines).encode(); z=gzip.compress(raw,9)
open("data.b64","w").write(base64.b64encode(z).decode()); print(len(raw),len(z),len(base64.b64encode(z)))

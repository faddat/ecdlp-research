import json,gzip,base64
R=json.load(open("rawA.json"))+json.load(open("rawB.json"))
out={}
for x in R:
    k="%d_%s"%(x["bits"],x["fold"]);d=out.setdefault(k,{"J":x["J"],"DB":x["DB"],"r":{},"c":{}})
    d["r"][x["curve"]]=x["r"]
    v=d["c"].setdefault(x["curve"],[0,0,0,0,0])  # inst, ok, adds, dps, cyc
    v[0]+=1;v[1]+=x["ok"];v[2]+=x["adds"];v[3]+=x["dps"];v[4]+=sum(x["cyc"])
for k,d in out.items(): d["r"]=[d["r"][c] for c in sorted(d["r"],key=int)] ; d["c"]=[d["c"][c] for c in sorted(d["c"],key=int)]
open("data.b64","w").write(base64.b64encode(gzip.compress(json.dumps(out,separators=(",",":")).encode(),9)).decode())

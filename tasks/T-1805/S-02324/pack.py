import json,gzip,base64
R=json.load(open("raw.json"));out={}
for x in R:
    k="%s_%d"%(x["walk"],x["J"]);d=out.setdefault(k,{}).setdefault(x["curve"],[0]*10)
    d[0]+=x["adds"];d[1]+=x["cyc"][1]
    for q in range(8): d[2+q]+=x["rw2"][q]
    d.append(0) if False else None
out={k:[v[c] for c in sorted(v)] for k,v in out.items()}
open("data.b64","w").write(base64.b64encode(gzip.compress(json.dumps(out,separators=(",",":")).encode(),9)).decode())

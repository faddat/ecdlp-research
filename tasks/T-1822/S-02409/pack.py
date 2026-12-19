import json,gzip,base64
raw=json.load(open("raw.json")); cur=json.load(open("curves48.json"))[:8]
ARM={"C":0,"R1":1,"R2":2}
rows=[[ARM[x["arm"]],x["curve"],x["inst"],x["db"],x["J"],x["n"],x["found"],x["adds"],x["restarts"],x["dps"],x["dpend"],x["useless"],x["aborts"],sum(x["cyc"]),x["pre"]] for x in raw]
rows.sort()
d={"cols":"arm,curve,inst,db,J,n,found,adds,restarts,dps,dpend,useless,aborts,cyc,pre","curves":[{k:c[k] for k in("p","b","r","P","beta","lam")} for c in cur],"rows":rows}
b=base64.b64encode(gzip.compress(json.dumps(d,separators=(",",":")).encode(),9)).decode()
open("data.b64","w").write(b); print(len(b))

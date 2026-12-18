import json, subprocess, statistics, sys
curves=json.load(open("curves.json")); TR=60
rows=[]; wsel={}
for c in curves:
    for d in c["d"]:
        args=[str(c["p"]),str(c["b"]),str(c["r"]),str(c["P"][0]),str(c["P"][1]),str(d)]
        best=None
        for w in (4,6,8,10):
            out=subprocess.run(["./cheon"]+args+["6","99",str(w)],capture_output=True,text=True).stdout.strip().splitlines()
            m=statistics.mean(json.loads(l)["adds"] for l in out)
            if best is None or m<best[0]: best=(m,w)
        w=best[1]; wsel[f'{c["bits"]}_{d}']=w
        out=subprocess.run(["./cheon"]+args+[str(TR),str(1000+d),str(w)],capture_output=True,text=True).stdout.strip().splitlines()
        for l in out:
            j=json.loads(l); j["bits"]=c["bits"]; rows.append(j)
        print(c["bits"],d,w,round(statistics.mean(json.loads(l)["adds"] for l in out)),all(json.loads(l)["ok"] for l in out),flush=True)
with open("data.jsonl","w") as f:
    for j in rows: f.write(json.dumps(j,separators=(",",":"))+"\n")
json.dump(wsel,open("wsel.json","w"))

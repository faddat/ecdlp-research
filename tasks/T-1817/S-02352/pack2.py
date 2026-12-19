import json,gzip,base64
rows=[]
for f in ("rawA.json","rawC.json","rawB.json","rawD.json"):
    for x in json.load(open(f)):
        rows.append([x["bits"],0 if x["fold"]=="g3" else 1,x["curve"],x["inst"],x["ok"],x["adds"],x["dps"],sum(x["cyc"]),x["J"],x["DB"],x["r"]])
open("data.b64","w").write(base64.b64encode(gzip.compress(json.dumps(rows,separators=(",",":")).encode(),9)).decode())
print(len(rows))

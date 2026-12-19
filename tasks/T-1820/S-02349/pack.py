import json,gzip,base64,glob
out={"enum":{},"walk":{}}
for f in sorted(glob.glob("enum*.jsonl")):
    b=int(f[4:6]);out["enum"][b]=[json.loads(l) for l in open(f)]
R=[]
for f in sorted(glob.glob("walk2[0-9].json")): R+=json.load(open(f))
for x in R:
    k="%d_%d_%d_%s"%(x["bits"],x["J"],x["DB"],x["arm"]);d=out["walk"].setdefault(k,{"adds":[],"ok":[],"ab":[],"rdr":[],"ns":[],"r":x["r"]})
    d["adds"].append(x["adds"]);d["ok"].append(x["ok"]);d["ab"].append(x["aborts"]);d["rdr"].append(x["rdr"]);d["ns"].append(int(x["ns"]))
open("data.b64","w").write(base64.b64encode(gzip.compress(json.dumps(out,separators=(",",":")).encode(),9)).decode())

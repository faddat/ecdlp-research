import json,gzip,base64
R=json.load(open("raw.json"));rows=[[x["rule"],x["DB"],x["curve"],x["inst"],x["ok"],x["adds"],x["restarts"],x["r"],x["clk"],x["cyc"] and sum(x["cyc"])] for x in R]
open("data.b64","w").write(base64.b64encode(gzip.compress(json.dumps(rows,separators=(",",":")).encode(),9)).decode());print(len(rows))

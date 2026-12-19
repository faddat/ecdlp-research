import json,gzip,base64
R=json.load(open("raw.json"));rows=[[x["arm"],x["curve"],x["inst"],x["ok"],x["adds"],x["cyc"][1],x["cyc"][2],x["cyc"][3]]+x["rw2"] for x in R]
open("data.b64","w").write(base64.b64encode(gzip.compress(json.dumps(rows,separators=(",",":")).encode(),9)).decode());print(len(rows))

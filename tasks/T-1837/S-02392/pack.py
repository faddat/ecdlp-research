import json,gzip,base64
rows=[json.loads(l) for l in open("chunks.jsonl")]
out=[[d["J"],d["seed"],d["steps"],d["cap"]]+d["ev"]+d["el"] for d in rows]
open("data.b64","w").write(base64.b64encode(gzip.compress(json.dumps(out,separators=(",",":")).encode(),9)).decode());print(len(out))

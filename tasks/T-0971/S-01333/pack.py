import json, zlib, base64, os
from analyze import HF, RF
cs = json.load(open("curves.json")); F = json.load(open("final.json")); G = {}
for w in F: G.setdefault((w['curve'], w['m'], w['h']), []).append([w[k] for k in (HF if w['h'] >= 0 else RF)])
groups = [dict(curve=k[0], m=k[1], h=k[2], rows=v) for k, v in sorted(G.items())]
raw = json.dumps(dict(curves=cs, groups=groups), separators=(',', ':')).encode()
open('results.z64', 'w').write(base64.b64encode(zlib.compress(raw, 9)).decode()); print(len(raw), os.path.getsize('results.z64'), len(F))

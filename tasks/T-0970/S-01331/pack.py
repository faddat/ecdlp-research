import json, zlib, base64, os
from analyze import RF
cs = json.load(open("curves.json")); F = json.load(open("final.json")); T = json.load(open("tune.json"))
G = {}
for w in F: G.setdefault((w['curve'], w['logw'], w['v'], w['s'], w['db'], w['K']), []).append([w[k] for k in RF])
groups = [dict(curve=k[0], logw=k[1], v=k[2], s=k[3], db=k[4], K=k[5], rows=v) for k, v in sorted(G.items())]
A = {}
for w in T:
    k = (w['curve'], w['logw'], w['v'], w['s'], w['db'], w['K']); a = A.setdefault(k, [0, 0, 0, 0]); a[0] += 1; a[1] += int(bool(w['ver']) and not w['cens']); a[2] += w['ops']; a[3] += w['starts']
tune = [list(k) + v for k, v in sorted(A.items())]
raw = json.dumps(dict(curves=cs, groups=groups, tune=tune), separators=(',', ':')).encode()
open('results.z64', 'w').write(base64.b64encode(zlib.compress(raw, 9)).decode()); print(len(raw), os.path.getsize('results.z64'), len(F), len(tune))

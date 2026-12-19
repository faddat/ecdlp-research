import json,gzip,base64
rows=[json.loads(l) for l in open('raw.jsonl')]
rows.sort(key=lambda r:(r['bits'],r['curve'],r['inst']))
K=("bits","curve","inst","ok","n","found","adds","addC","addE","addK","nC","nE","nK","restarts","useless","ab0","aborts")
cols={k:[] for k in K}
for r in rows:
    assert r['seed']==1000*r['bits']+r['curve']+1 and r['adds']%16==0
    for k in K: cols[k].append(r[k])
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(cols,separators=(',',':')).encode(),9)).decode()); print(len(rows),len(open('data.b64').read()))

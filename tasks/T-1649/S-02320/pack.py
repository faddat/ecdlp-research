import json,gzip,base64
raw=json.load(open('raw.json')); raw.sort(key=lambda r:(r['walk'],r['J'],r['rule'],r['curve'],r['inst']))
K=("ok","n","found","adds","retrap","aborts","dps","restarts","longcyc")
cols={k:[] for k in K+("walk","J","rule","curve","inst","c2","c3","c4","c5p")}
for r in raw:
    assert r['seed']==44000+r['curve']+1 and r['adds']%16==0
    for k in K: cols[k].append(r[k])
    cols["walk"].append(0 if r["walk"]=="neg" else 1); cols["J"].append(r["J"]); cols["rule"].append(r["rule"]); cols["curve"].append(r["curve"]); cols["inst"].append(r["inst"])
    cols["c2"].append(r["cyc"][1]); cols["c3"].append(r["cyc"][2]); cols["c4"].append(r["cyc"][3]); cols["c5p"].append(sum(r["cyc"][4:]))
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(cols,separators=(',',':')).encode(),9)).decode()); print(len(raw),len(open('data.b64').read()))

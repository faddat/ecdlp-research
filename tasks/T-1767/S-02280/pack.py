import json,gzip,base64
raw=json.load(open('raw.json')); raw.sort(key=lambda r:(r['J'],r['db'],r['qpm'],r['curve'],r['inst']))
cols={k:[] for k in("J","db","q","curve","inst","ok","n","found","a16","ab","er","ed","dps","cyc2","cyc3","cyc4")}
for r in raw:
    assert r['adds']%16==0 and r['seed']==44000+r['curve']+1 and r['ok']==1 and r['found']==r['n']
    for k,v in (("J",r['J']),("db",r['db']),("q",r['qpm']),("curve",r['curve']),("inst",r['inst']),("ok",r['ok']),("n",r['n']),("found",r['found']),("a16",r['adds']//16),("ab",r['aborts']),("er",r['escr']),("ed",r['escd']),("dps",r['dps']),("cyc2",r['cyc'][1]),("cyc3",r['cyc'][2]),("cyc4",r['cyc'][3])): cols[k].append(v)
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(cols,separators=(',',':')).encode(),9)).decode());print(len(raw),len(open('data.b64').read()))

import json,gzip,base64
raw=json.load(open('raw.json')); raw.sort(key=lambda r:(r['bits'],r['closed'],r['curve'],r['inst']))
cell={};C={k:[] for k in("a16","c1","c2","c3","c4","ab","lc","rs","dps","ok")}
for r in raw:
    assert r['adds']%16==0 and r['seed']==1000*r['bits']+r['curve']+1 and (r['ok']==0 or r['found']==r['n'])
    c=cell.setdefault("%d,%d"%(r['bits'],r['closed']),{"cnt":0,"db":r['db'],"pre":0}); c["cnt"]+=1; c["pre"]+=r['pre']
    C["a16"].append(r['adds']//16)
    for k in("c1","c2","c3","c4"): C[k].append(r[k])
    C["ab"].append(r['aborts']); C["lc"].append(r['longcyc']); C["rs"].append(r['restarts']); C["dps"].append(r['dps']); C["ok"].append(r['ok'])
for k,c in cell.items(): c["nt"]=c["cnt"]//20; assert c["nt"]*20==c["cnt"]
D={"NJ":384,"cell":cell,"cols":C}
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(D,separators=(',',':')).encode(),9)).decode());print(len(raw),len(open('data.b64').read()),sum(1-r['ok'] for r in raw))

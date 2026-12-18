import json,gzip,base64,math
CUR={b:json.load(open("curves%d.json"%b)) for b in (44,48)}
raw=json.load(open('raw.json')); raw.sort(key=lambda r:(r['bits'],r['rule'],r['curve'],r['inst']))
cell={};C={"a64":[],"rd":[],"c2":[],"c3":[],"c4":[],"c1":[],"lc":[],"cp":[],"sv":[]}
for r in raw:
    sq=math.sqrt(CUR[r['bits']][r['curve']]['r']); assert r['adds']%64==0 and r['seed']==1000*r['bits']+r['curve']+1
    if r['ok']: assert r['found']==r['n']
    sv=1 if (r['ok'] and r['adds']+11*r['restarts']<int(8.0*sq)) else 0
    c=cell.setdefault("%d,%d"%(r['bits'],r['rule']),{"cnt":0,"db":r['db']}); c["cnt"]+=1
    C["a64"].append(r['adds']//64); C["rd"].append(r['restarts']-(r['adds']>>r['db']))
    for k in("c1","c2","c3","c4"): C[k].append(r[k])
    C["lc"].append(r['longcyc']); C["cp"].append(r['aborts']); C["sv"].append(sv)
for k,c in cell.items(): c["nt"]=c["cnt"]//20; assert c["nt"]*20==c["cnt"]
D={"NJ":256,"cell":cell,"cols":C}
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(D,separators=(',',':')).encode(),9)).decode());print(len(raw),sum(C["sv"]),len(open('data.b64').read()))

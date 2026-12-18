import json,gzip,base64,math
CUR={b:json.load(open("curves%d.json"%b)) for b in (40,44,48)}
raw=json.load(open('raw.json')); raw.sort(key=lambda r:(r['bits'],r['k'],r['rule'],r['curve'],r['inst']))
cell={};C={k:[] for k in("a64","dd","pm","pd","lc","z","u","cy")}
for r in raw:
    assert r['ok']==1 and r['found']==r['n'] and r['adds']%64==0 and r['seed']==1000*r['bits']+r['curve']+1
    c=cell.setdefault("%d,%d,%d"%(r['bits'],r['k'],r['rule']),{"cnt":0,"db":r['db'],"pdist":0}); c["cnt"]+=1; c["pdist"]+=r['pdpdist']
    C["a64"].append(r['adds']//64); C["dd"].append(r['dps']-(r['adds']>>r['db'])); C["pm"].append(r['pdpmax']); C["pd"].append(r['dps']-r['pdp'])
    C["lc"].append(r['longcyc']); C["z"].append(r['ab0']); C["u"].append(r['useless']); C["cy"].append(r['c1']+r['c2']+r['c3']+r['c4'])
for k,c in cell.items(): c["nt"]=c["cnt"]//20; assert c["nt"]*20==c["cnt"]
D={"NJ":256,"cell":cell,"cols":C}
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(D,separators=(',',':')).encode(),9)).decode());print(len(raw),len(open('data.b64').read()))

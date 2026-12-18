import json,gzip,base64
raw=json.load(open('raw.json')); hist=json.load(open('hist.json'))
raw.sort(key=lambda r:(r['bits'],r['mod'],r['curve'],r['inst']))
cell={};C={k:[] for k in("a64","dd","rs","cy","lc","ok")}
for r in raw:
    assert r['ok']==1 and r['found']==r['n'] and r['adds']%64==0 and r['seed']==1000*r['bits']+r['curve']+1
    cell.setdefault("%s,%d"%(r['mod'],r['bits']),{"cnt":0,"db":r['db']})["cnt"]+=1
    C["a64"].append(r['adds']//64); C["dd"].append(r['dps']-(r['adds']>>r['db'])); C["rs"].append(r['restarts'])
    C["cy"].append(r['c1']+r['c2']+r['c3']+r['c4']); C["lc"].append(r['longcyc']+r['aborts']); C["ok"].append(r['ok'])
for k,c in cell.items(): c["nt"]=c["cnt"]//20; assert c["nt"]*20==c["cnt"]
D={"NJ":256,"cell":cell,"cols":C,"hist":hist}
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(D,separators=(',',':')).encode(),9)).decode());print(len(raw),len(open('data.b64').read()))

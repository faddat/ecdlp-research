import json,gzip,base64,math
raw=json.load(open('raw.json')); raw.sort(key=lambda r:(r['bits'],r['W'],r['curve'],r['inst']))
cell={};C={"aw":[],"rd":[],"dd":[],"u":[]}
for r in raw:
    assert r['ok']==1 and r['found']==r['n'] and r['adds']%r['W']==0 and r['seed']==1000*r['bits']+r['curve']+1
    c=cell.setdefault("%d,%d"%(r['bits'],r['W']),{"cnt":0,"db":r['db'],"nsc":[0]*20,"lc":0,"cp":0,"z":0}); c["cnt"]+=1; c["nsc"][r['curve']]+=r['ns']
    C["aw"].append(r['adds']//r['W']); C["rd"].append(r['restarts']-(r['adds']>>r['db'])); C["dd"].append(r['dps']-(r['adds']>>r['db'])); C["u"].append(r['useless'])
    c["lc"]+=r['longcyc']; c["cp"]+=r['aborts']; c["z"]+=r['ab0']
for k,c in cell.items(): c["nt"]=c["cnt"]//20; assert c["nt"]*20==c["cnt"]; c["nsc"]=[int(x/1000) for x in c["nsc"]]   # microseconds per curve
D={"cell":cell,"cols":C}
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(D,separators=(',',':')).encode(),9)).decode());print(len(raw),len(open('data.b64').read()))

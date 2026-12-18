import json,gzip,base64
raw=json.load(open('raw.json'))
raw.sort(key=lambda r:(r['bits'],r['s'],r['curve'],r['inst']))
ns={};cell={};C={k:[] for k in("a64","rs")}
for r in raw:
    kk="%d,%d,%d"%(r['bits'],r['curve'],r['inst']); ns.setdefault(kk,r['n']); assert ns[kk]==r['n'] and r['ok']==1 and r['found']==r['n'] and r['seed']==1000*r['bits']+r['curve']+1
    assert r['adds']%64==0
    c=cell.setdefault("%d,%d"%(r['bits'],r['s']),{"nt":0,"cnt":0,"lc":0,"cp":0,"z":0,"u":0,"dp":0,"pre":0,"cy":0,"dbl":0}); c["cnt"]+=1
    C["a64"].append(r['adds']//64);C["rs"].append(r['restarts'])
    for k,v in (("lc",r['longcyc']),("cp",r['aborts']),("z",r['ab0']),("u",r['useless']),("dp",r['dps']),("pre",r['pre']),("cy",r['c1']+r['c2']+r['c3']+r['c4']),("dbl",r['dbl'])): c[k]+=v
for c in cell.values(): c["nt"]=c["cnt"]//20; assert c["nt"]*20==c["cnt"]
D={"NJ":256,"cell":cell,"n":ns,"cols":C}
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(D,separators=(',',':')).encode(),9)).decode());print(len(raw),len(open('data.b64').read()))

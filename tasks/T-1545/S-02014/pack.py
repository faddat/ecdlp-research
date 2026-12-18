import json,gzip,base64
raw=json.load(open('raw.json'))
raw.sort(key=lambda r:(r['bits'],r['k'],r['cap'],r['curve'],r['inst']))
ns={};cell={};samp=[];cnt={}
cols={"w0":[],"dps":[],"rep":[],"sl":[]}
for r in raw:
    kk="%d,%d,%d"%(r['bits'],r['curve'],r['inst']); ns.setdefault(kk,r['n']); assert ns[kk]==r['n'] and r['ok']==1 and r['found']==r['n']
    ck="%d,%d,%d"%(r['bits'],r['k'],r['cap']); c=cell.setdefault(ck,{"db":r['db'],"maxrestarts":0,"cnt":0}); assert c["db"]==r['db'] and r['seed']==1000*r['bits']+r['curve']+1
    c["maxrestarts"]=max(c["maxrestarts"],r['restarts']);c["cnt"]+=1
    assert r['adds']%64==0
    cols["w0"].append(r['adds']+11*r['restarts']);cols["dps"].append(r['dps']);cols["rep"].append(r['repadds']);cols["sl"].append(r['s1']+r['s2'])
    if r['s1']+r['s2']<=6000 and cnt.get(ck,0)<3: cnt[ck]=cnt.get(ck,0)+1; samp.append([r['bits'],r['k'],r['cap'],r['curve'],r['inst'],r['s1'],r['s2'],str(r['sd1']),str(r['sd2'])])
D={"NJ":64,"cell":cell,"n":ns,"cols":cols,"samples":samp}
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(D,separators=(',',':')).encode(),9)).decode());print(len(raw),len(samp),len(open('data.b64').read()))

import json,gzip,base64
raw=json.load(open('raw.json')); raw.sort(key=lambda r:(r['J'],r['pl'],r['curve'],r['inst']))
cell={};C={k:[] for k in("a16","ab","rs","ok")}; C["cyc"]=[[] for _ in range(12)]
for r in raw:
    assert r['adds']%16==0 and r['seed']==1000*44+r['curve']+1 and (r['ok']==0 or r['found']==r['n'])
    c=cell.setdefault("%d,%d"%(r['J'],r['pl']),{"cnt":0,"pre":0}); c["cnt"]+=1; c["pre"]+=r['pre']
    C["a16"].append(r['adds']//16); C["ab"].append(r['aborts']+r['longcyc']); C["rs"].append(r['restarts']); C["ok"].append(r['ok'])
    for q in range(12): C["cyc"][q].append(r['cyc'][q])
for k,c in cell.items(): c["nt"]=c["cnt"]//20; assert c["nt"]*20==c["cnt"]
D={"cell":cell,"cols":C}
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(D,separators=(',',':')).encode(),9)).decode());print(len(raw),len(open('data.b64').read()),sum(1-r['ok'] for r in raw))

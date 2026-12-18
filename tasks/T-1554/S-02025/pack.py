import json,gzip,base64,math
SS=(1,2,3,4,5,6,8,12,16,20,24,0)
CUR={b:json.load(open("curves%d.json"%b)) for b in (32,36,40,44)}
r1=json.load(open('raw1.json')); r2=json.load(open('raw2.json')); old=json.load(open('../../T-1552/w/raw.json'))
BIG2={32:(3,4,6,0),44:(4,6)}
def plan(b,s):
    if b==32: return (60,'r2') if s in BIG2[32] else (20,'r1')
    if b==36: return (20,'r1')
    if b==40: return (25,'r1') if 1<=s<=6 else (25,'old')
    if s in (4,6): return (60,'r2')
    if s in (8,0): return (60,'old')
    return (15,'r1') if s in (1,2,3,5) else (15,'old')
src={'r1':r1,'r2':r2,'old':old}
sel=[]
for name,rows in src.items():
    for r in rows:
        nt,nm=plan(r['bits'],r['s'])
        if nm==name and r['inst']<nt: sel.append(r)
sel.sort(key=lambda r:(r['bits'],r['s'],r['curve'],r['inst']))
cell={};C={"a64":[],"rd":[],"sv":[]}
for r in sel:
    sq=math.sqrt(CUR[r['bits']][r['curve']]['r']); assert r['adds']%64==0 and r['seed']==1000*r['bits']+r['curve']+1
    if r['ok']: assert r['found']==r['n']
    sv=1 if (r['ok'] and r['adds']+11*r['restarts']<int(8.0*sq)) else 0
    c=cell.setdefault("%d,%d"%(r['bits'],r['s']),{"cnt":0,"db":r['db'],"lc":0,"cp":0,"z":0,"u":0,"dp":0,"pre":0}); c["cnt"]+=1
    C["a64"].append(r['adds']//64); C["rd"].append(r['restarts']-((r['adds'])>>r['db'])); C["sv"].append(sv)
    for k,v in (("lc",r['longcyc']),("cp",r['aborts']),("z",r['ab0']),("u",r['useless']),("dp",r['dps']),("pre",r['pre'])): c[k]+=v
for k,c in cell.items(): c["nt"]=c["cnt"]//20; assert c["nt"]*20==c["cnt"]
D={"NJ":64,"cell":cell,"cols":C}
open('data.b64','w').write(base64.b64encode(gzip.compress(json.dumps(D,separators=(',',':')).encode(),9)).decode());print(len(sel),sum(C["sv"]),len(open('data.b64').read()))

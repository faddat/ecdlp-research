import json, statistics
data=json.load(open('data.json'))
curves={c['bits']:c for c in data['curves']}
def add(Pt,Qt,p):
    if Pt is None: return Qt
    if Qt is None: return Pt
    x1,y1=Pt; x2,y2=Qt
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1)*pow(2*y1,-1,p))%p if Pt==Qt else ((y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,Pt,p):
    R=None
    while k:
        if k&1: R=add(R,Pt,p)
        Pt=add(Pt,Pt,p); k>>=1
    return R
inst={}
for i in data['instances']:
    c=curves[i['bits']]
    assert mul(i['k'],tuple(c['P']),c['p'])==tuple(i['Q']), i
    inst[(i['bits'],i['idx'])]=i['k']
hdr=data['row_header']; rows=[dict(zip(hdr,r)) for r in data['rows']]
assert len(rows)==600
seen=set()
for r in rows:
    assert r['found']==1 and r['k']==inst[(r['bits'],r['idx'])]
    assert (r['bits'],r['idx'],r['J']) not in seen; seen.add((r['bits'],r['idx'],r['J']))
out={"ok":True,"n_solves":600,"all_k_verified":True}
for bits in (44,48):
    for J in (8,20,64,256,1024,4096):
        rs=[r for r in rows if r['bits']==bits and r['J']==J]
        assert len(rs)==50
        out[f"{bits}bit_J{J}_mean_additions_M"]=round(statistics.mean(r['additions'] for r in rs)/1e6,3)
        out[f"{bits}bit_J{J}_mean_ns_per_step"]=round(statistics.mean(r['ns_per_step'] for r in rs),2)
        out[f"{bits}bit_J{J}_mean_total_s"]=round(statistics.mean((r['elapsed_ns']+r['precomp_ns'])/1e9 for r in rs),4)
print(json.dumps(out))

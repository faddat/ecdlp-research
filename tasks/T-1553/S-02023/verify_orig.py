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
    assert mul(i['k'],tuple(c['P']),c['p'])==tuple(i['Q'])
    inst[(i['bits'],i['idx'])]=i['k']
hdr=data['row_header']; rows=[dict(zip(hdr,r)) for r in data['rows']]
assert len(rows)==1200
seen=set()
for r in rows:
    assert r['found']==1 and r['k']==inst[(r['bits'],r['idx'])]
    key=(r['bits'],r['idx'],r['dpbits'],r['capmult']); assert key not in seen; seen.add(key)
out={"ok":True,"n_solves":1200,"all_k_verified":True}
for bits in (40,44):
    for dp in (8,12):
        for cap in (2,4,8,16,40,0):
            rs=[r for r in rows if r['bits']==bits and r['dpbits']==dp and r['capmult']==cap]
            assert len(rs)==50
            out[f"{bits}bit_dp{dp}_c{cap}_mean_add_M"]=round(statistics.mean(r['additions'] for r in rs)/1e6,3)
            out[f"{bits}bit_dp{dp}_c{cap}_waste_frac"]=round(statistics.mean(r['capped_additions']/r['additions'] for r in rs),3)
print(json.dumps(out))

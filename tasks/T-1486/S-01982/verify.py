import json, statistics, math
# Self-contained verifier: checks curve/instance certificates and recomputes
# cell aggregates from the shipped per-solve records in data.json.
D=json.load(open('data.json'))
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p; return (x3,(lam*(x1-x3)-y1)%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
curves={(c['bits'],c['arm']):c for c in D['curves']}
for c in D['curves']:
    p,r,b=c['p'],c['r'],c['b']; P=tuple(c['P'])
    assert (P[1]*P[1]-P[0]**3-b)%p==0
    assert mul(r,P,p) is None
    assert pow(c['zeta'],3,p)==1 and c['zeta']!=1
    assert mul(c['lambda'],P,p)==(c['zeta']*P[0]%p,P[1])
inst={(i['bits'],i['arm'],i['idx']):i for i in D['instances']}
for i in D['instances']:
    c=curves[(i['bits'],i['arm'])]
    assert mul(i['k'],tuple(c['P']),c['p'])==tuple(i['Q'])
rows=[dict(zip(D['row_header'],r)) for r in D['rows']]
assert len(rows)==1200, len(rows)
for row in rows:
    i=inst[(row['bits'],row['arm'],row['idx'])]
    assert row['found']==1 and row['k']==i['k']
cells={}
for bits in (44,48):
    for variant in (0,1):
        for W in (1,4,16,64,256,1024):
            rs=[r for r in rows if r['bits']==bits and r['variant']==variant and r['W']==W]
            assert len(rs)==50
            cells[f"{bits}_{variant}_{W}"]={
                "ns_per_step_mean":round(statistics.mean([r['ns_per_step'] for r in rs]),3),
                "additions_mean":round(statistics.mean([r['additions'] for r in rs]),1),
                "elapsed_s_mean":round(statistics.mean([r['elapsed_ns'] for r in rs])/1e9,3)}
opt={}
for bits in (44,48):
    for variant,name in ((0,'plain'),(1,'class')):
        opt[f"{bits}_{name}"]=min((1,4,16,64,256,1024),
            key=lambda W:cells[f"{bits}_{variant}_{W}"]['elapsed_s_mean'])
print(json.dumps({"ok":True,"solves":len(rows),"instances":len(inst),
                  "optimal_W_total_work":opt,"cells":cells}))

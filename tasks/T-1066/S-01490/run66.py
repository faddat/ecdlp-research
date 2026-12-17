import sys, json, random, math, time
sys.path.insert(0,'.')
from cover2 import *
from sympy import primerange
CURVES = {
 1: [Curve(0,0,0,0,-2,[(3,5)],"y2=x3-2",True), Curve(0,0,0,0,2,[(-1,1)],"y2=x3+2",True), Curve(0,0,0,0,3,[(1,2)],"y2=x3+3",True),
     Curve(0,0,1,-1,0,[(0,0)],"37a1",False), Curve(0,1,1,0,0,[(0,0)],"43a1",False)],
 2: [Curve(0,0,0,0,17,[(-2,3),(-1,4)],"y2=x3+17",True), Curve(0,0,0,0,-11,[(3,4),(15,58)],"y2=x3-11",True), Curve(0,0,0,0,-26,[(3,1),(35,207)],"y2=x3-26",True), Curve(0,0,0,0,-39,[(10,31),(22,103)],"y2=x3-39",True),
     Curve(0,1,1,-2,0,[(-1,1),(0,0)],"389a1",False)],
}
rng = random.Random(66)
allp = [p for p in primerange(128, 16385) if p % 3 == 1]
sel = {}
for p in allp:
    sel[p] = True
rank2p = [p for p in allp if p <= 2048] + rng.sample([p for p in allp if p > 2048], 60)
out = []
for rho, cl in CURVES.items():
    for C in cl:
        assert all(C.on(g) for g in C.gens), C.name
        G = gram(C); det = G[0][0] if rho == 1 else G[0][0]*G[1][1]-G[0][1]**2
        assert det > (0.04 if rho == 1 else 0.1), (C.name, det)
        t = time.time(); n = 0
        for p in (allp if rho == 1 else rank2p):
            if not good(C, p): continue
            r = hcover(C, G, p)
            if r is None: continue
            row = dict(curve=C.name, cm=C.cm, rank=rho, p=p, H=r['H'], cover=r['cover'], reg=det)
            row['kappa'] = r['cover'] / (r['H']**(2/rho) * det**(1/rho))
            if p <= 1000:
                bc, cnt = brute(C, G, p, r['cover']); row['brute'] = bc; row['brute_cosets'] = cnt
            out.append(row); n += 1
        print(C.name, rho, round(det,5), n, round(time.time()-t,1), flush=True)
json.dump(out, open('cover_results.json','w'))

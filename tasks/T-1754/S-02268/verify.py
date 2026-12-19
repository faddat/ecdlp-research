import json, math, statistics, collections
d = json.load(open("data.json"))
rows = d["rows"]  # ci,si,J,n,additions,cyc2,cyc3,cyc4,restarts
agg = collections.defaultdict(lambda: [0,0,0,0])
per = collections.defaultdict(list)
for ci,si,J,n,add,c2,c3,c4,rst in rows:
    a = agg[(n,J)]; a[0]+=add; a[1]+=c2; a[2]+=c3; a[3]+=c4
    per[(n,J)].append(c2/add)
out = {"restarts_total": sum(r[8] for r in rows), "table": {}, "loglog": {}, "hazard": {}, "median": {}}
for n in (2000,8000,31250,125000):
    out["table"][str(n)] = {}
    for J in (8,16,24,32,48,64,96):
        add,c2,c3,c4 = agg[(n,J)]
        rate = c2/add; exc = rate - 1/(2*J)
        out["table"][str(n)][str(J)] = {"additions":add,"lag2":c2,"lag3":c3,"lag4":c4,
            "lag2_rate":round(rate,6),"excess":round(exc,6),"excess_J2":round(exc*J*J,2),
            "excess_over_baseline":round(exc*2*J,3)}
        out["median"][f"n{n}_J{J}"] = round(statistics.median(per[(n,J)]),6)
    pts = [(math.log(J), math.log(agg[(n,J)][1]/agg[(n,J)][0]-1/(2*J))) for J in (16,24,32,48,64,96)]
    mx = sum(p[0] for p in pts)/len(pts); my = sum(p[1] for p in pts)/len(pts)
    slope = sum((x-mx)*(y-my) for x,y in pts)/sum((x-mx)**2 for x,y in pts)
    inter = my - slope*mx
    ss = sum((y-(inter+slope*x))**2 for x,y in pts); tt = sum((y-my)**2 for x,y in pts)
    out["loglog"][str(n)] = {"slope_Jge16":round(slope,3),"R2":round(1-ss/tt,4),
                             "c_geo":round(math.exp(my+2*mx),2)}
def g(u):
    return 1-(1-math.exp(-u))/u if u > 1e-9 else u/2
for J in (8,16,24,32,48,64,96):
    pts = [(n, agg[(n,J)][1]/agg[(n,J)][0]-1/(2*J)) for n in (2000,8000,31250,125000)]
    best = None
    for i in range(-4000,1001):
        h = 10**(i/500)
        gs = [g(h*n) for n,_ in pts]
        den = sum(x*x for x in gs)
        if den == 0: continue
        L = sum(x*e for x,(_,e) in zip(gs,pts))/den
        if L <= 0 or L > 0.6: continue
        err = sum((e-L*x)**2 for x,(_,e) in zip(gs,pts))
        if best is None or err < best[0]: best = (err,h,L)
    err,h,L = best
    out["hazard"][str(J)] = {"h":float(f"{h:.3e}"),"inv_h":round(1/h),"L":round(L,4),
                             "rmse":round(math.sqrt(err/4),5),"h_J2":round(h*J*J,3)}
print(json.dumps(out, indent=1, sort_keys=True))

#!/usr/bin/env python3
"""Stdlib verifier for T-1472: checkpoint/restart resilience of DP rho (36/40/44 bits, W=64)."""
import base64, gzip, json, math, os, random
H = os.path.dirname(os.path.abspath(__file__))
MT = (0.5, 2, 8); CK = (0, 256, 64, 16, 4, 1)
def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=(3*P[0]*P[0]+a)*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,a,p):
    R=None
    while k:
        if k&1: R=add(R,P,a,p)
        P=add(P,P,a,p); k>>=1
    return R
curves = {b: json.load(open(os.path.join(H,"curves%d.json"%b)))[:10] for b in (36,40,44)}
ncert = 0
for b,cl in curves.items():
    assert len(cl) == 10
    for c in cl:
        p,a,bb,r,P = c["p"],c["a"],c["b"],c["r"],tuple(c["P"])
        assert isprime(p) and isprime(r) and p.bit_length()==b and (4*a**3+27*bb*bb)%p!=0
        assert (P[1]**2-P[0]**3-a*P[0]-bb)%p==0 and abs(p+1-r)**2<=4*p and r>4*math.isqrt(p)+2 and mul(r,P,a,p) is None
        ncert += 1
def sqrt_med(b): return math.isqrt(sorted(c["r"] for c in curves[b])[5])
def cells(b):
    s = sqrt_med(b); out = [("free",0,0)]
    for m in MT:
        for k in CK: out.append((m,(s//k if k else 0),int(m*s)))
    return out
D = json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
rows = [dict(zip(D["cols"],x)) for x in D["rows"]]
cal = json.load(open(os.path.join(H,"calib.json")))["ns_per_add_median_of_5"]
ser = [json.loads(l) for l in open(os.path.join(H,"ser.jsonl"))]
def ols(xs,ys):
    n=len(xs); mx=sum(xs)/n; my=sum(ys)/n; b=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs); return my-b*mx, b
a_disk,b_disk = ols([s["n"] for s in ser],[s["disk_ns"] for s in ser]); a_mem,b_mem = ols([s["n"] for s in ser],[s["mem_ns"] for s in ser])
# basic record checks
byk = {}
for x in rows:
    c = curves[x["bits"]][x["curve"]]
    assert 0 < x["n"] < c["r"] and mul(x["n"],tuple(c["P"]),c["a"],c["p"]) is not None
    byk.setdefault((x["bits"],x["cell"]),[]).append(x)
    byk_pair = (x["bits"],x["curve"],x["inst"])
pair_n = {}
for x in rows: assert pair_n.setdefault((x["bits"],x["curve"],x["inst"]),x["n"]) == x["n"]     # same hidden n in every cell
out = {"ok":True,"curves_certified":ncert,"solves_verified":len(rows),"cells":len(byk),"min_solves_per_cell":min(len(v) for v in byk.values()),"paired_instances":len(pair_n)}
free = {}
for b in (36,40,44):
    for x in byk[(b,0)]: free[(b,x["curve"],x["inst"])] = x["adds"]
mean = lambda v: sum(v)/len(v)
def bootidx(n,seed,B=1000):
    rng=random.Random(seed); return [[int(rng.random()*n) for _ in range(n)] for _ in range(B)]
tot_crash_dev = 0.0
res = {}
for b in (36,40,44):
    s = sqrt_med(b); cl = cells(b); nsa = cal[str(b)]
    for mi,m in enumerate(MT):
        rate = {}
        for ki,k in enumerate(CK):
            ci = 1 + mi*len(CK) + ki; v = sorted(byk[(b,ci)],key=lambda x:(x["curve"],x["inst"])); name,ck,mt = cl[ci]
            assert all(x["adds"] >= 0 for x in v)
            if ck: assert all(abs(x["ckpts"] - x["adds"]//ck) <= 1 for x in v)
            else: assert all(x["ckpts"] == 0 for x in v)
            # crash process sanity: total crashes vs Poisson expectation sum(adds)/mtbc (the clock also counts crash-free solves' lifetimes)
            ex = sum(x["adds"] for x in v)/mt; ob = sum(x["crashes"] for x in v); tot_crash_dev = max(tot_crash_dev, abs(ob-ex)/math.sqrt(ex))
            fr = [free[(b,x["curve"],x["inst"])] for x in v]
            adds = [x["adds"] for x in v]
            disk = [x["adds"] + (x["ckpts"]*a_disk + x["sumck"]*b_disk)/nsa for x in v]
            memc = [x["adds"] + (x["ckpts"]*a_mem + x["sumck"]*b_mem)/nsa for x in v]
            res[(b,mi,ki)] = dict(adds=adds,disk=disk,mem=memc,fr=fr,ck=ck,crashes=mean([x["crashes"] for x in v]),ckpts=mean([x["ckpts"] for x in v]),
                                  sumck=sum(x["sumck"] for x in v)/max(1,sum(x["ckpts"] for x in v)),lost=mean([x["lostdp"] for x in v]))
out["max_crash_count_deviation_sigma"] = round(tot_crash_dev,2)
rngs = {b: bootidx(100,b) for b in (36,40,44)}
for b in (36,40,44):
    s = sqrt_med(b); nsa = cal[str(b)]
    fr_mean = mean(list(res[(b,0,0)]["fr"])); out["b%d_free_adds_over_sqrtr"%b] = round(fr_mean/s,3)
    for mi,m in enumerate(MT):
        tag = "b%d_m%s"%(b,str(m).replace(".","p"))
        for kind in ("adds","disk","mem"):
            means = [mean(res[(b,mi,ki)][kind]) for ki in range(len(CK))]
            # bootstrap of the argmin over checkpoint intervals (ignoring C=0 as a candidate for the optimum of the checkpointed runs)
            votes = {}
            for idx in rngs[b]:
                mm = [sum(res[(b,mi,ki)][kind][i] for i in idx)/len(idx) for ki in range(len(CK))]
                j = min(range(1,len(CK)),key=lambda q:mm[q]) ; votes[j]=votes.get(j,0)+1
            best = min(range(1,len(CK)),key=lambda q:means[q])
            if kind != "adds":
                out[tag+"_%s_best_C_div"%kind] = CK[best]
                out[tag+"_%s_best_vote_share"%kind] = round(votes.get(best,0)/len(rngs[b]),2)
                out[tag+"_%s_best_over_free"%kind] = round(means[best]/fr_mean,3)
                out[tag+"_%s_noCkpt_over_free"%kind] = round(means[0]/fr_mean,3)
        for ki in range(len(CK)):
            r_ = res[(b,mi,ki)]
            if ki == 1 or ki == 3 or ki == 5 or ki == 0:
                out[tag+"_C%d_adds_over_free"%CK[ki]] = round(mean(r_["adds"])/fr_mean,3)
                out[tag+"_C%d_lost_frac"%CK[ki]] = round(1-fr_mean/mean(r_["adds"]),3)
        # Young/Daly: C* = sqrt(2 delta MTBC), delta = cost of a checkpoint of the mean stored count, in additions
        st = res[(b,mi,3)]["sumck"]; dd = (a_disk + b_disk*st)/nsa; dm = (a_mem + b_mem*st)/nsa
        out[tag+"_YD_C_disk_over_sqrtr"] = round(math.sqrt(2*dd*m*s)/s,3); out[tag+"_YD_C_mem_over_sqrtr"] = round(math.sqrt(2*dm*m*s)/s,4)
out["calib_disk_alpha_us"] = round(a_disk/1000,1); out["calib_disk_beta_ns_per_rec"] = round(b_disk,1)
out["calib_mem_alpha_ns"] = round(a_mem,0); out["calib_mem_beta_ns_per_rec"] = round(b_mem,2)
if os.environ.get("TABLE"):
    for b in (36,40,44):
        s = sqrt_med(b); fr_mean = mean(res[(b,0,0)]["fr"]); print("bits",b,"sqrt(r_med)",s,"free mean/sqrt r %.3f"%(fr_mean/s))
        for mi,m in enumerate(MT):
            for ki,k in enumerate(CK):
                r_ = res[(b,mi,ki)]; print("  mtbc %.1f sqrt r  C=sqrt r/%s  adds/free %.3f  disk-total/free %.3f  mem-total/free %.3f  crashes %.2f  ckpts %.1f  avg stored at ckpt %.0f  lost DPs %.0f"%(m,k or "inf",mean(r_["adds"])/fr_mean,mean(r_["disk"])/fr_mean,mean(r_["mem"])/fr_mean,r_["crashes"],r_["ckpts"],r_["sumck"],r_["lost"]))
print(json.dumps(out,sort_keys=True,separators=(",",":")))

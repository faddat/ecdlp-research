#!/usr/bin/env python3
"""Stdlib verifier for T-1455: batch sort-merge vs hash-table DP collision detection (36/40/44 bits, W=64)."""
import base64, gzip, json, math, os, random
H = os.path.dirname(os.path.abspath(__file__)); W = 64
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
curves = {b: json.load(open(os.path.join(H,"curves%d.json"%b))) for b in (36,40,44)}
ncert = 0
for b,cl in curves.items():
    for c in cl:
        p,a,bb,r,P = c["p"],c["a"],c["b"],c["r"],tuple(c["P"])
        assert isprime(p) and isprime(r) and p.bit_length()==b and (4*a**3+27*bb*bb)%p!=0
        assert (P[1]**2-P[0]**3-a*P[0]-bb)%p==0 and abs(p+1-r)**2<=4*p and r>4*math.isqrt(p)+2 and mul(r,P,a,p) is None
        ncert += 1
D = json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
rows = [dict(zip(D["cols"],x)) for x in D["rows"]]
nver = 0
for x in rows:
    c = curves[x["bits"]][x["curve"]]; P = tuple(c["P"])
    assert 0 < x["n"] < c["r"] and x["ok"] == 1
    assert mul(x["n"],P,c["a"],c["p"]) is not None
    x["t_detect"] *= W; x["t_pair"] *= W; x["t_coll"] *= W
    assert x["t_coll"] <= x["t_pair"] <= x["t_detect"]
    if x["B"]: assert x["dps"] == x["flushes"]*x["B"] and x["probes"] == 0 and x["dps"]-x["B"] <= x["peak"] <= x["dps"]   # solved at the flush that fills the B-th slot
    else: assert x["flushes"] == 0 and x["probes"] >= x["dps"] and x["t_pair"] == x["t_detect"]
    nver += 1
mean = lambda v: sum(v)/len(v)
def boot(v,seed,B_=1000):
    rng=random.Random(seed);n=len(v);m=sorted(sum(v[int(rng.random()*n)] for _ in range(n))/n for _ in range(B_));return m[int(.025*B_)],m[int(.975*B_)]
cells = {}
for x in rows: cells.setdefault((x["bits"],x["dens"],x["B"]),[]).append(x)
S = {}
for k,v in sorted(cells.items()):
    b,dn,B = k; sq=[math.sqrt(curves[b][x["curve"]]["r"]) for x in v]
    T=[x["t_detect"]/s for x,s in zip(v,sq)]; wst=[(x["t_detect"]-x["t_coll"])/s for x,s in zip(v,sq)]
    bd=[(x["t_detect"]-x["t_pair"])/s for x,s in zip(v,sq)]; lag=[(x["t_pair"]-x["t_coll"])/s for x,s in zip(v,sq)]
    frac=[(x["t_detect"]-x["t_pair"])/x["t_detect"] for x in v]
    S[k]=dict(n=len(v),T=T,Tm=mean(T),Tci=boot(T,sum(k[:2][0:1])+k[2]+ord(dn)),wst=mean(wst),bd=mean(bd),bdci=boot(bd,k[2]+ord(dn)+11),lag=mean(lag),frac=mean(frac),fracci=boot(frac,k[2]+ord(dn)+13),
              peak=mean([x["peak"] for x in v]),peakci=boot([x["peak"] for x in v],k[2]+ord(dn)+17),dps=mean([x["dps"] for x in v]),
              sortc=mean([x["sort_cmp"] for x in v]),mergec=mean([x["merge_cmp"] for x in v]),bsc=mean([x["bs_cmp"] for x in v]),probes=mean([x["probes"] for x in v]),
              d=v[0]["dpbits"])
out = {"ok":True,"curves_certified":ncert,"solves_verified":nver,"cells":len(S),"min_solves_per_cell":min(s["n"] for s in S.values())}
for b in (36,40,44):
    for dn in "AB":
        base=S[(b,dn,0)]; pre="b%d%s"%(b,dn)
        out[pre+"_dpbits"]=base["d"]; out[pre+"_hash_T"]=round(base["Tm"],3); out[pre+"_hash_probes_per_dp"]=round(base["probes"]/base["dps"],3)
        pts=[]
        for B in (64,256,1024,4096):
            s=S[(b,dn,B)]; k=pre+"_B%d"%B
            out[k+"_T"]=round(s["Tm"],3); out[k+"_batch_delay"]=round(s["bd"],4); out[k+"_delay_frac"]=round(s["frac"],4)
            out[k+"_sort_cmp"]=round(s["sortc"]); out[k+"_merge_cmp"]=round(s["mergec"]); out[k+"_peak"]=round(s["peak"])
            pts.append((B,s["frac"]))
        # B at which batching delay reaches 1% of total additions: log-log interpolation between the bracketing measured B
        # (extrapolation from the two smallest B if every cell is above 1%)
        lp=[(math.log(B),math.log(f)) for B,f in pts]; lt=math.log(0.01); seg=None
        for (x0,y0),(x1,y1) in zip(lp,lp[1:]):
            if y0<=lt<=y1: seg=((x0,y0),(x1,y1)); break
        if seg is None: seg=(lp[0],lp[1])
        (x0,y0),(x1,y1)=seg; sl=(y1-y0)/(x1-x0); b1=math.exp(x0+(lt-y0)/sl)
        sqr=mean([math.sqrt(curves[b][i]["r"]) for i in range(10)])
        out[pre+"_B_at_1pct"]=round(b1); out[pre+"_K_B1pct_over_sqrtr_times_2d"]=round(b1*2**base["d"]/sqr,4)
        out[pre+"_hash_peak"]=round(base["peak"])
if os.environ.get("TABLE"):
    for k,s in sorted(S.items()):
        print(k,"d%d n%d T %.3f [%.3f,%.3f] waste %.3f lag %.3f batch_delay %.4f [%.4f,%.4f] frac %.4f [%.4f,%.4f] peak %.0f [%.0f,%.0f] dps %.0f sort %.0f merge %.0f bs %.0f probes %.0f"%(s["d"],s["n"],s["Tm"],*s["Tci"],s["wst"],s["lag"],s["bd"],*s["bdci"],s["frac"],*s["fracci"],s["peak"],*s["peakci"],s["dps"],s["sortc"],s["mergec"],s["bsc"],s["probes"]))
print(json.dumps(out,sort_keys=True,separators=(",",":")))

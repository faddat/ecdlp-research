#!/usr/bin/env python3
"""Stdlib verifier for T-1430: negation-map vs plain r-adding DP rho, jump-table sizes 16..4096, 40/44/48 bits."""
import base64, gzip, json, math, os, random
H = os.path.dirname(os.path.abspath(__file__)); SQ2 = math.sqrt(2)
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
curves = {b: json.load(open(os.path.join(H,"curves%d.json"%b))) for b in (40,44,48)}
ncert = 0
for b,cl in curves.items():
    for c in cl:
        p,a,bb,r,P = c["p"],c["a"],c["b"],c["r"],tuple(c["P"])
        assert isprime(p) and isprime(r) and p.bit_length()==b and (4*a**3+27*bb*bb)%p!=0
        assert (P[1]**2-P[0]**3-a*P[0]-bb)%p==0 and abs(p+1-r)**2<=4*p and r>4*math.isqrt(p)+2 and mul(r,P,a,p) is None
        ncert += 1
D = json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read())))
rows = [dict(zip(D["cols"],x)) for x in D["rows"]]
pairs = {}; ncens=[0]
for x in rows:
    c = curves[x["bits"]][x["curve"]]
    if x["ok"] != 1:
        assert (x["bits"],x["L"],x["neg"])==(48,4,1) and x["adds"] >= 80*math.sqrt(c["r"])-64   # censored at the 80 sqrt(r) cap
        ncens[0]+=1
    assert 0 < x["n"] < c["r"] and mul(x["n"],tuple(c["P"]),c["a"],c["p"]) is not None
    pairs.setdefault((x["bits"],x["L"],x["curve"],x["inst"]),{})[x["neg"]] = x
npairs = 0
for k,v in pairs.items():
    assert set(v) == {0,1} and v[0]["n"] == v[1]["n"]     # paired: same curve, same hidden n, same jump table
    assert v[0]["cyc"] == 0
    npairs += 1
mean = lambda v: sum(v)/len(v)
cells = {}
for k,v in pairs.items(): cells.setdefault((k[0],k[1]),[]).append(v)
def boot_ratio(pl,ng,seed,B_=1000):
    rng=random.Random(seed);n=len(pl);m=[]
    for _ in range(B_):
        idx=[int(rng.random()*n) for _ in range(n)];m.append(sum(pl[i] for i in idx)/sum(ng[i] for i in idx))
    m.sort();return m[int(.025*B_)],m[int(.975*B_)]
def boot_mean(v,seed,B_=1000):
    rng=random.Random(seed);n=len(v);m=sorted(sum(v[int(rng.random()*n)] for _ in range(n))/n for _ in range(B_));return m[int(.025*B_)],m[int(.975*B_)]
out = {"ok":True,"curves_certified":ncert,"pairs":npairs,"solves_verified":len(rows)-ncens[0],"censored_unsolved":ncens[0],"cells":len(cells),"min_pairs_per_cell":min(len(v) for v in cells.values())}
S = {}
for (b,L),v in sorted(cells.items()):
    sq=[math.sqrt(curves[b][x[0]["curve"]]["r"]) for x in v]
    pl=[x[0]["adds"]/s for x,s in zip(v,sq)]; ng=[x[1]["adds"]/s for x,s in zip(v,sq)]
    sp=mean(pl)/mean(ng); lo,hi=boot_ratio(pl,ng,b*100+L)
    cyc=1e5*sum(x[1]["cyc"] for x in v)/sum(x[1]["adds"] for x in v); ab=1e5*sum(x[1]["aborts"] for x in v)/sum(x[1]["adds"] for x in v)
    abp=1e5*sum(x[0]["aborts"] for x in v)/sum(x[0]["adds"] for x in v)
    nsp=1e6*sum(x[0]["ns"] for x in v)/sum(x[0]["adds"] for x in v); nsn=1e6*sum(x[1]["ns"] for x in v)/sum(x[1]["adds"] for x in v)
    S[(b,L)]=dict(pl=mean(pl),plci=boot_mean(pl,b+L),ng=mean(ng),ngci=boot_mean(ng,b+L+1),sp=sp,lo=lo,hi=hi,cyc=cyc,ab=ab,abp=abp,nsp=nsp,nsn=nsn,n=len(v))
    k="b%d_s%d"%(b,2**L)
    out[k+"_plain"]=round(mean(pl),3); out[k+"_neg"]=round(mean(ng),3); out[k+"_speedup"]=round(sp,3)
    out[k+"_sp_lo"]=round(lo,3); out[k+"_sp_hi"]=round(hi,3); out[k+"_cyc_per_1e5"]=round(cyc,1); out[k+"_aborts_per_1e5"]=round(ab,2)
    out[k+"_ns_plain"]=round(nsp,1); out[k+"_ns_neg"]=round(nsn,1)
for b in (40,44,48):
    ok5=[2**L for (bb,L),s in sorted(S.items()) if bb==b and s["sp"]>=0.95*SQ2]
    out["b%d_smallest_s_within_5pct_point"%b]=ok5[0] if ok5 else 0
    ok5c=[2**L for (bb,L),s in sorted(S.items()) if bb==b and s["hi"]>=0.95*SQ2 and s["lo"]<=1.05*SQ2]
    out["b%d_smallest_s_within_5pct_ci_overlap"%b]=ok5c[0] if ok5c else 0
if os.environ.get("TABLE"):
    for k,s in sorted(S.items()):
        print(k[0],2**k[1],"plain %.3f [%.3f,%.3f] neg %.3f [%.3f,%.3f] speedup %.3f [%.3f,%.3f] cyc/1e5 %.1f aborts/1e5 neg %.2f plain %.2f ns/step plain %.1f neg %.1f"%(s["pl"],*s["plci"],s["ng"],*s["ngci"],s["sp"],s["lo"],s["hi"],s["cyc"],s["ab"],s["abp"],s["nsp"],s["nsn"]))
print(json.dumps(out,sort_keys=True,separators=(",",":")))

#!/usr/bin/env python3
"""Stdlib verifier for T-1436 (multi-target DP rho theta sweep). Recertifies the 4 curves, regenerates every planted
target set from (seed,inst) and compares its digest with the digest of the recovered logarithms, then recomputes
cell means, bootstrap CIs, the waste fit and the optimal-theta table from data.json."""
import json, math, os, random
H = os.path.dirname(os.path.abspath(__file__)); W = 128; M64 = (1 << 64) - 1; MM = (1 << 61) - 1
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
curves = {b: json.load(open(os.path.join(H,"curves%d.json"%b))) for b in (36,40)}
ncert = 0
for b,cl in curves.items():
    for c in cl:
        p,a,bb,r,P = c["p"],c["a"],c["b"],c["r"],tuple(c["P"])
        assert isprime(p) and isprime(r) and p.bit_length()==b and (4*a**3+27*bb*bb)%p!=0
        assert (P[1]**2-P[0]**3-a*P[0]-bb)%p==0 and abs(p+1-r)**2<=4*p and r>4*math.isqrt(p)+2 and mul(r,P,a,p) is None
        ncert += 1
D = json.load(open(os.path.join(H,"data.json")))
cols = D["cols"]; rows = [dict(zip(cols,r)) for r in D["rows"]]
def planted_digest(seed, inst, T, r):
    st = ((seed*0x9E3779B97F4A7C15) & M64) ^ (((inst+1)*0xD1B54A32D192ED03) & M64); dig = 0
    for i in range(1, T+1):
        st = (st+0x9E3779B97F4A7C15) & M64; z = st
        z = ((z^(z>>30))*0xBF58476D1CE4E5B9) & M64; z = ((z^(z>>27))*0x94D049BB133111EB) & M64; z ^= z>>31
        dig = (dig + ((1+z%(r-1)) % MM)*i) % MM
    return dig
nver = 0
for x in rows:
    c = curves[x["bits"]][x["curve"]]
    seed = 100000*x["bits"] + 1000*x["T"] + 10*x["dpb"] + x["curve"] + 1
    assert x["ok"] == 1 and x["useful"] == x["T"]
    assert planted_digest(seed, x["inst"], x["T"], c["r"]) == x["dig"]
    nver += 1
cells = {}
for x in rows: cells.setdefault((x["bits"],x["T"],x["dpb"]),[]).append(x)
mean = lambda v: sum(v)/len(v)
def boot(v, seed, B=1000):
    rng = random.Random(seed); n = len(v); m = sorted(sum(v[int(rng.random()*n)] for _ in range(n))/n for _ in range(B))
    return m[int(.025*B)], m[int(.975*B)]
S = {}
for (b,T,d),v in sorted(cells.items()):
    walk=[x["adds"]/T for x in v]; tot=[(x["adds"]+x["seed"])/T for x in v]
    S[(b,T,d)] = dict(n=len(v), walk=mean(walk), wci=boot(walk,b*1000+T+d), tot=mean(tot), tci=boot(tot,b*1000+T+d+7),
                      seedper=sum(x["seed"] for x in v)/sum(x["trails"] for x in v), ab=mean([x["aborted"] for x in v]))
out = {"ok": True, "curves_certified": ncert, "solves_verified": nver, "min_instances_per_cell": min(s["n"] for s in S.values()), "cells": len(S)}
fits = {}
for b in (36,40):
    for T in (16,64,256):
        ds = sorted(d for (bb,TT,d) in S if bb==b and TT==T)
        X = [W*2**d/T for d in ds if d>=6]; Y = [S[(b,T,d)]["walk"] for d in ds if d>=6]
        n=len(X); mx=mean(X); my=mean(Y); sxx=sum((x-mx)**2 for x in X); beta=sum((x-mx)*(y-my) for x,y in zip(X,Y))/sxx; alpha=my-beta*mx
        ssr=sum((y-alpha-beta*x)**2 for x,y in zip(X,Y)); sst=sum((y-my)**2 for y in Y)
        sig = mean([S[(b,T,d)]["seedper"] for d in ds])
        dstar = 0.5*math.log2(sig*alpha*T/(beta*W)) if beta>0 else float("nan")
        best_tot = min(ds, key=lambda d: S[(b,T,d)]["tot"]); best_walk = min(ds, key=lambda d: S[(b,T,d)]["walk"])
        k = "b%d_T%d" % (b,T)
        out[k+"_alpha"] = round(alpha); out[k+"_beta"] = round(beta,2); out[k+"_r2"] = round(1-ssr/sst,3)
        out[k+"_seed_per_trail"] = round(sig,2); out[k+"_dstar_model"] = round(dstar,1)
        out[k+"_d_best_total"] = best_tot; out[k+"_d_best_walk"] = best_walk
        out[k+"_tot_best"] = round(S[(b,T,best_tot)]["tot"])
        out[k+"_tot_d6"] = round(S[(b,T,6)]["tot"]); out[k+"_tot_d12"] = round(S[(b,T,12)]["tot"])
        out[k+"_slope_per_target"] = round(beta*W/T,2); out[k+"_walk_d3_over_d6"] = round(S[(b,T,3)]["walk"]/S[(b,T,6)]["walk"],3)
        fits[(b,T)] = beta*W/T
        out[k+"_walk_d12_over_d6"] = round(S[(b,T,12)]["walk"]/S[(b,T,6)]["walk"],3)
for b in (36,40):
    X=[W/T for T in (16,64,256)];Y=[fits[(b,T)] for T in (16,64,256)];mx=mean(X);my=mean(Y)
    c1=sum((x-mx)*(y-my) for x,y in zip(X,Y))/sum((x-mx)**2 for x in X);c2=my-c1*mx
    out["b%d_c2_per_target_waste"%b]=round(c2,2);out["b%d_c1_lockstep_term"%b]=round(c1,2)
if os.environ.get("TABLE"):
    for k,s in sorted(S.items()):
        print(k,"n%d walk %.0f [%.0f,%.0f] total %.0f [%.0f,%.0f] seed/trail %.2f aborted %.2f"%(s["n"],s["walk"],*s["wci"],s["tot"],*s["tci"],s["seedper"],s["ab"]))
print(json.dumps(out,sort_keys=True,separators=(",",":")))

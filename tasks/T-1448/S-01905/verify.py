#!/usr/bin/env python3
"""T-1448 R38.1 verifier: recertifies curves, verifies all solves,
replays lossy DP-storage policies (w-bit fingerprints + Bloom front-end)
over recorded DP-arrival streams, recomputes aggregates + bootstrap CIs.
Stdlib only. Prints one flat JSON object; TABLE=1 prints the full table."""
import json, math, os, random, base64, struct
from collections import Counter, defaultdict

CURVES = [
 {"bits":36,"p":68719476731,"c":5,"a":48345,"b":11,"r":34359613333,"cof":2,"P":[37475629960,50232999098]},
 {"bits":40,"p":1099511627689,"c":87,"a":52345,"b":4,"r":1099511576851,"cof":1,"P":[40252942708,5547252624]},
 {"bits":44,"p":17592186044399,"c":17,"a":56345,"b":3,"r":8796095216423,"cof":2,"P":[9247345599003,6838506785409]},
]
WS = [16,20,24,28,32]
BLOOM_M, BLOOM_K = 8192, 7

def isprime(n):
    if n<2: return False
    for q in [2,3,5,7,11,13,17,19,23,29,31,37]:
        if n%q==0: return n==q
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in [2,325,9375,28178,450775,9780504,1795265022]:
        if a%n==0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def add(P,Q,p,a):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    lam=((3*x1*x1+a)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(lam*lam-x1-x2)%p
    return (x3,(lam*(x1-x3)-y1)%p)

def mul(k,P,p,a):
    R=None
    while k:
        if k&1: R=add(R,P,p,a)
        P=add(P,P,p,a); k>>=1
    return R

def splitmix64(x):
    x=(x+0x9e3779b97f4a7c15)&0xFFFFFFFFFFFFFFFF
    x=((x^(x>>30))*0xbf58476d1ce4e5b9)&0xFFFFFFFFFFFFFFFF
    x=((x^(x>>27))*0x94d049bb133111eb)&0xFFFFFFFFFFFFFFFF
    return x^(x>>31)

def false_candidates(stream,w):
    """Candidate entries a w-bit-fingerprint table returns that are not the
    true mate. Last arrival is the true colliding DP (full-x table in the
    collector); its fingerprint matches include the mate, subtracted once.
    Each false candidate costs 1 verification op (full-x compare)."""
    cnt=Counter(); f=0
    for idx,fp in enumerate(stream):
        key=fp>>(32-w); m=cnt[key]
        f += max(m-1,0) if idx==len(stream)-1 else m
        cnt[key]+=1
    return f

def bloom_false_positives(stream):
    """Bloom front-end (m bits, k hashes from splitmix64 of fingerprint):
    arrivals before the last whose Bloom query hits although the exact
    fingerprint was never inserted -> 1 wasted full-table lookup each."""
    bits=bytearray(BLOOM_M//8); seen=set(); fp_count=0
    for idx,fp in enumerate(stream):
        hs=[splitmix64(fp+i*0x9e3779b97f4a7c15)%BLOOM_M for i in range(BLOOM_K)]
        if idx<len(stream)-1 and fp not in seen and all(bits[h//8]>>(h%8)&1 for h in hs):
            fp_count+=1
        seen.add(fp)
        for h in hs: bits[h//8]|=1<<(h%8)
    return fp_count

def boot_ci(vals,rng,B=1000):
    n=len(vals); means=sorted(sum(vals[rng.randrange(n)] for _ in range(n))/n for _ in range(B))
    return means[int(0.025*B)], means[int(0.975*B)-1]

def main():
    curves={c["bits"]:c for c in CURVES}
    for c in CURVES:
        p,a,b,r,P=c["p"],c["a"],c["b"],c["r"],tuple(c["P"])
        assert isprime(p) and isprime(r), "primality"
        assert (4*a**3+27*b*b)%p!=0, "discriminant"
        assert (P[1]*P[1]-(P[0]**3+a*P[0]+b))%p==0, "P on curve"
        assert mul(r,P,p,a) is None, "[r]P=O (r prime => order r)"
        assert abs(c["cof"]*r-(p+1))<=2*math.isqrt(p)+2, "Hasse"
    data=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"data.json")))
    by=defaultdict(list); replayed=0
    for s in data["solves"]:
        s["bits"]=s["b"]; s["found"]=s["f"]; s["additions"]=s["a"]; s["restarts"]=s["r"]
        if "s" in s:  # full stream included for first 10 solves/size: replay and cross-check counts
            raw=base64.b85decode(s["s"])
            stream=list(struct.unpack("<%dI"%(len(raw)//4),raw))
            assert len(stream)-1==s["stored"], "stream stored"
            for w in WS:
                assert false_candidates(stream,w)==s["false"][str(w)], ("replay false",w)
            assert bloom_false_positives(stream)==s["bloom"], "replay bloom"
            replayed+=1
        by[s["bits"]].append(s)
    out={"ok":True,"curves_certified":len(CURVES)}
    rng=random.Random(1448)
    total=0
    for bits in sorted(by):
        ss=by[bits]; c=curves[bits]; sq=math.sqrt(c["r"])
        assert len(ss)==100, (bits,len(ss))
        for s in ss:
            assert mul(s["found"],tuple(c["P"]),c["p"],c["a"])==mul(s["n"],tuple(c["P"]),c["p"],c["a"]), "solve verify"
        total+=len(ss)
        stored=[s["stored"] for s in ss]
        out[f"b{bits}_solves"]=len(ss)
        out[f"b{bits}_d"]=ss[0]["d"]
        out[f"b{bits}_add_per_sqrt_r"]=round(sum(s["additions"] for s in ss)/len(ss)/sq,3)
        out[f"b{bits}_stored_mean"]=round(sum(stored)/len(stored),1)
        out[f"b{bits}_restarts_mean"]=round(sum(s["restarts"] for s in ss)/len(ss),2)
        for w in WS:
            falses=[s["false"][str(w)] for s in ss]
            preds=[S*(S-1)/2*2**-w for S in stored]
            mf=sum(falses)/len(falses); mp=sum(preds)/len(preds)
            lo,hi=boot_ci(falses,rng)
            out[f"b{bits}_w{w}_false_mean"]=round(mf,3)
            out[f"b{bits}_w{w}_false_ci_lo"]=round(lo,3)
            out[f"b{bits}_w{w}_false_ci_hi"]=round(hi,3)
            out[f"b{bits}_w{w}_pred_mean"]=round(mp,3)
            out[f"b{bits}_w{w}_ratio"]=round(mf/mp,2) if mp>0.01 else -1
            # table bytes: fingerprint w/8 + 16B coefficients (a,b as u64) per stored DP
            out[f"b{bits}_w{w}_table_bytes"]=round(sum(stored)/len(stored)*((w+7)//8+16))
        out[f"b{bits}_full_table_bytes"]=round(sum(stored)/len(stored)*(8+16))
        bf=[s["bloom"] for s in ss]
        out[f"b{bits}_bloom_fp_mean"]=round(sum(bf)/len(bf),3)
        if os.environ.get("TABLE"):
            print(bits,"d",ss[0]["d"],"add/sqrt_r",out[f"b{bits}_add_per_sqrt_r"],
                  "stored",out[f"b{bits}_stored_mean"],"bloom_fp",out[f"b{bits}_bloom_fp_mean"])
            for w in WS:
                print("  w",w,"false",out[f"b{bits}_w{w}_false_mean"],
                      "CI",out[f"b{bits}_w{w}_false_ci_lo"],out[f"b{bits}_w{w}_false_ci_hi"],
                      "pred",out[f"b{bits}_w{w}_pred_mean"],"ratio",out[f"b{bits}_w{w}_ratio"],
                      "bytes",out[f"b{bits}_w{w}_table_bytes"])
    out["total_solves"]=total; out["streams_replayed"]=replayed
    out["cells"]=len(by)*len(WS)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))

if __name__=="__main__":
    main()

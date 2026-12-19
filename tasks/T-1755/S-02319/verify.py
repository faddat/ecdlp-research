#!/usr/bin/env python3
"""Stdlib verifier for T-1755: three-way addition partition (clean DP trails / DP trails with >= 1 escape / capped trails) of the negation-map DP walk
at J = 256, DB = 10, 16 walkers, lag 2-4 window, random-jump escape, trail cap 20J, for 40..60 bit j=0 curves. Re-certifies all curves, regenerates every planted
scalar (found == n), recomputes shares and cluster-bootstrap (over curves) CIs."""
import base64, gzip, json, math, os, random
H=os.path.dirname(os.path.abspath(__file__)); M64=(1<<64)-1
def isprime(n):
    if n<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%q==0: return n==q
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0]:
        if (P[1]+Q[1])%p==0: return None
        l=3*P[0]*P[0]*pow(2*P[1],-1,p)%p
    else: l=(Q[1]-P[1])*pow(Q[0]-P[0],-1,p)%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
def mul(k,P,p):
    R=None
    while k:
        if k&1: R=add(R,P,p)
        P=add(P,P,p); k>>=1
    return R
def certify(c):
    p,b,r,P,beta,lam=c["p"],c["b"],c["r"],tuple(c["P"]),c["beta"],c["lam"]
    assert isprime(p) and isprime(r) and p%3==1 and (P[1]**2-P[0]**3-b)%p==0
    assert abs(p+1-r)<=2*math.isqrt(p)+1 and r>4*math.isqrt(p)+2 and mul(r,P,p) is None
    assert (beta*beta+beta+1)%p==0 and (lam*lam+lam+1)%r==0 and mul(lam,P,p)==((beta*P[0])%p,P[1])
def planted_n(r,seed,t):
    s=(seed*0xD1B54A32D192ED03 ^ ((t+1)*0x9E3779B97F4A7C15&M64))&M64
    s=(s+0x9E3779B97F4A7C15)&M64; z=s; z=((z^(z>>30))*0xBF58476D1CE4E5B9)&M64; z=((z^(z>>27))*0x94D049BB133111EB)&M64; z^=z>>31
    return 1+z%(r-1)
def main():
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read()))); N=len(D["bits"])
    CUR={}; mism=0
    for b in sorted(set(D["bits"])):
        CUR[b]=json.load(open(os.path.join(H,"curves%d.json"%b)))
        for c in CUR[b]: certify(c)
    for i in range(N):
        c=CUR[D["bits"][i]][D["curve"][i]]
        if D["ok"][i]!=1 or D["found"][i]!=D["n"][i] or planted_n(c["r"],1000*D["bits"][i]+D["curve"][i]+1,D["inst"][i])!=D["n"][i]: mism+=1
    out={"runs":N,"mismatches":mism}
    per={}
    for i in range(N):
        b=D["bits"][i]; cu=D["curve"][i]
        s=per.setdefault(b,{}).setdefault(cu,[0]*8)
        for j,k in enumerate(("adds","addC","addE","addK","nC","nE","nK")): s[j]+=D[k][i]
        s[7]+=1
    rng=random.Random(1755); B=2000
    def shares(S):
        t=sum(v[0] for v in S); return [sum(v[j] for v in S)/t for j in (1,2,3)]+[1-sum(v[j] for v in S for j in (1,2,3))/t]
    pooled=[]
    for b in sorted(per):
        cur=sorted(per[b]); S=[per[b][c] for c in cur]; pt=shares(S)
        bs=[shares([S[rng.randrange(len(S))] for _ in S]) for _ in range(B)]
        out["bits%d_solves"%b]=sum(v[7] for v in S); out["bits%d_curves"%b]=len(S)
        for j,nm in enumerate(("clean","escaped","capped","unfinished")):
            v=sorted(x[j] for x in bs); out["bits%d_%s"%(b,nm)]=round(pt[j],4); out["bits%d_%s_ci"%(b,nm)]=[round(v[int(.025*B)],4),round(v[int(.975*B)],4)]
        out["bits%d_capped_trails_per_solve"%b]=round(sum(v[6] for v in S)/sum(v[7] for v in S),3)
        out["bits%d_cost_over_sqrt_r"%b]=round(sum(v[0] for v in S)/sum(v[7] for v in S)/math.sqrt(sum(CUR[b][c]["r"] for c in cur)/len(cur)),3)
        if b<=48: pooled+=S
    pt=shares(pooled); out["pooled_40_48_clean"]=round(pt[0],4); out["pooled_40_48_escaped"]=round(pt[1],4); out["pooled_40_48_capped"]=round(pt[2],4)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
main()

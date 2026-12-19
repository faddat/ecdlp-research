#!/usr/bin/env python3
"""Stdlib verifier for T-1649: paired period-2 cycle rates of the negation walk (A=2) and the order-6 class walk (A=6) on the same certified 44-bit j=0 curves.
Re-certifies the curves, checks found == planted n, recomputes raw integer lag-2 counts, per-addition rates, A_eff = 1/(J*rate), ratio of rates with cluster-bootstrap
(over curves) 95% CIs, the retrap-separated 'fresh entry' counts and additions/sqrt(r/A)."""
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
    CUR=json.load(open(os.path.join(H,"curves44.json")))
    for c in CUR: certify(c)
    D=json.loads(gzip.decompress(base64.b64decode(open(os.path.join(H,"data.b64")).read()))); N=len(D["ok"]); mism=0
    for i in range(N):
        c=CUR[D["curve"][i]]
        if D["ok"][i]!=1 or D["found"][i]!=D["n"][i] or planted_n(c["r"],44000+D["curve"][i]+1,D["inst"][i])!=D["n"][i]: mism+=1
    cell={}
    for i in range(N):
        k=(D["walk"][i],D["J"][i],D["rule"][i]); s=cell.setdefault(k,{}).setdefault(D["curve"][i],[0]*7)
        s[0]+=D["adds"][i]; s[1]+=D["c2"][i]; s[2]+=D["retrap"][i]; s[3]+=D["aborts"][i]; s[4]+=1; s[5]+=D["adds"][i]/math.sqrt(CUR[D["curve"][i]]["r"]/(2 if D["walk"][i]==0 else 6)); s[6]+=D["c3"][i]
    out={"runs":N,"mismatches":mism,"curves":len(CUR)}
    rng=random.Random(1649); B=2000; cu=list(range(len(CUR)))
    boots=[[rng.choice(cu) for _ in cu] for _ in range(B)]
    def tot(S,idx,j): return sum(S[c][j] for c in idx)
    for J in (64,256):
        for rule in (1,2):
            A={w:cell[(w,J,rule)] for w in (0,1)}; tag="J%d_rule%d"%(J,rule)
            for w,nm in ((0,"neg"),(1,"g6")):
                S=A[w]; adds=tot(S,cu,0); c2=tot(S,cu,1); rt=tot(S,cu,2)
                out[tag+"_"+nm+"_solves"]=tot(S,cu,4); out[tag+"_"+nm+"_adds"]=adds; out[tag+"_"+nm+"_lag2"]=c2; out[tag+"_"+nm+"_retrap"]=rt; out[tag+"_"+nm+"_caps"]=tot(S,cu,3)
                out[tag+"_"+nm+"_rate"]=round(c2/adds,6); out[tag+"_"+nm+"_Aeff"]=round(adds/(J*c2),3); out[tag+"_"+nm+"_fresh_Aeff"]=round(adds/(J*(c2-rt)),3)
                bs=sorted(tot(S,b,5)/tot(S,b,4) for b in boots); pt=tot(S,cu,5)/tot(S,cu,4)
                out[tag+"_"+nm+"_cost_over_sqrt_r_over_A"]=round(pt,3); out[tag+"_"+nm+"_cost_ci"]=[round(bs[int(.025*B)],3),round(bs[int(.975*B)],3)]
            for key,fn in (("raw",lambda S,idx:tot(S,idx,1)/tot(S,idx,0)),("fresh",lambda S,idx:(tot(S,idx,1)-tot(S,idx,2))/tot(S,idx,0))):
                pt=fn(A[0],cu)/fn(A[1],cu); bs=sorted(fn(A[0],b)/fn(A[1],b) for b in boots)
                lo,hi=bs[int(.025*B)],bs[int(.975*B)]
                out[tag+"_ratio_"+key]=round(pt,3); out[tag+"_ratio_"+key+"_ci"]=[round(lo,3),round(hi,3)]; out[tag+"_ratio_"+key+"_contains3"]=bool(lo<=3<=hi)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))
main()

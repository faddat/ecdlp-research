#!/usr/bin/env python3
"""T-1320 verifier (stdlib only, no compiler): re-certifies the four j=0 curves, checks 100% of recorded Cheon
solves ([found]P == [n]P and [found^d]P == [n^d]P), recomputes per-cell statistics with 95% CIs, and runs live
blind Python replays (solver sees only p,b,r,P,d,Q1,Qd). Prints one compact JSON line."""
import json, math, os, random
HERE=os.path.dirname(os.path.abspath(__file__))
def isprime(n):
    if n<2: return False
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%a==0: return n==a
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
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
def factor(n):
    f=[];q=2
    while q*q<=n:
        if n%q==0:
            f.append(q)
            while n%q==0:n//=q
        q+=1 if q==2 else 2
    if n>1:f.append(n)
    return f
# ---- blind solver (Python): input = public data only ----
def cheon_blind(p,r,P,d,Q1,Qd):
    f=factor(r-1); eta=next(g for g in range(2,r) if all(pow(g,(r-1)//q,r)!=1 for q in f))
    e=(r-1)//d; m=math.isqrt(e-1)+1 if e>1 else 1
    c=pow(eta,d,r); table={}; Pj=P; s=1
    # baby points [eta^{d j}]P by scalar multiplication (windowless; this is the verifier, not the benchmark)
    for j in range(m):
        table.setdefault(mul(s,P,p),j); s=s*c%r
    cinv=pow(pow(c,m,r),-1,r); si=1; k0=None
    for i in range(m):
        q=mul(si,Qd,p)
        if q in table: k0=(i*m+table[q])%e; break
        si=si*cinv%r
    assert k0 is not None
    Q1p=mul(pow(eta,-k0,r),Q1,p); g=pow(eta,e,r); m2=math.isqrt(d-1)+1 if d>1 else 1
    t2={}; s=1
    for j in range(m2): t2.setdefault(mul(s,P,p),j); s=s*g%r
    gi=pow(pow(g,m2,r),-1,r); si=1; k1=None
    for i in range(m2):
        q=mul(si,Q1p,p)
        if q in t2: k1=(i*m2+t2[q])%d; break
        si=si*gi%r
    assert k1 is not None
    return pow(eta,(k0+e*k1)%(r-1),r)
def main():
    curves=json.load(open(os.path.join(HERE,"curves.json"))); C={c["bits"]:c for c in curves}
    ok=True
    for c in curves:
        p,r,b,P=c["p"],c["r"],c["b"],tuple(c["P"])
        ok&= isprime(p) and isprime(r) and p%3==1 and 4*math.isqrt(p)<r and abs(p+1-r)<=2*math.isqrt(p)+2
        ok&= (P[1]**2-P[0]**3-b)%p==0 and mul(r,P,p) is None
        ok&= pow(c["beta"],3,p)==1 and c["beta"]!=1 and (c["lam"]**2+c["lam"]+1)%r==0
        ok&= mul(c["lam"],P,p)==(c["beta"]*P[0]%p,P[1])
        ok&= all((r-1)%d==0 for d in c["d"])
    rows=[json.loads(l) for l in open(os.path.join(HERE,"data.jsonl"))]
    cells={}; checked=0; bad=0
    for R in rows:
        c=C[R["bits"]]; p,r,P=c["p"],c["r"],tuple(c["P"]); d=R["d"]; n=R["n"]; f=R["found"]
        good = R["ok"]==1 and f==n and 1<=n<r
        good &= mul(f,P,p)==mul(n,P,p) and mul(pow(f,d,r),P,p)==mul(pow(n,d,r),P,p)
        checked+=1; bad+= (not good)
        cells.setdefault((R["bits"],d),[]).append(R)
    ok&= bad==0
    summ={}
    for (bits,d),L in sorted(cells.items()):
        r=C[bits]["r"]; N=len(L); a=[x["adds"] for x in L]; mu=sum(a)/N
        sd=math.sqrt(sum((x-mu)**2 for x in a)/(N-1)); h=2.0*sd/math.sqrt(N)
        ideal=math.sqrt(r/d)+math.sqrt(d); base=0.5117*math.sqrt(r)
        summ[f"{bits}_{d}"]={"N":N,"mean_adds":round(mu,1),"ci95":[round(mu-h),round(mu+h)],"mem":L[0]["mem"],"w":L[0]["w"],
            "ops_over_sqrt(r/d)+sqrt(d)":round(mu/ideal,2),"speedup_vs_G6_rho_ideal":round(base/mu,2),
            "speedup_ci95":[round(base/(mu+h),2),round(base/(mu-h),2)]}
    ok&= all(v["N"]>=50 for v in summ.values()) and len(summ)==16
    live=[]
    rng=random.Random(5)
    for bits,d in ((24,6),(24,230),(24,4861),(28,651),(32,72153)):
        c=C[bits]; p,r,P=c["p"],c["r"],tuple(c["P"]); n=rng.randrange(1,r)
        Q1=mul(n,P,p); Qd=mul(pow(n,d,r),P,p)
        got=cheon_blind(p,r,P,d,Q1,Qd)     # n is never passed
        good=mul(got,P,p)==Q1 and mul(pow(got,d,r),P,p)==Qd
        live.append({"bits":bits,"d":d,"found_equals_n":got==n,"checks_ok":bool(good)})
        ok&= good and got==n
    print(json.dumps({"ok":bool(ok),"curves":len(curves),"solves":len(rows),"checked_100pct":checked,"failures":bad,"cells":summ,"live_blind_replays":live},separators=(",",":")))
main()

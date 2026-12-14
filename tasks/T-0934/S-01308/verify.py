#!/usr/bin/env python3
# Pure-Python verifier: checks every recovered n by [n]P == Q, rebuilds the table of median
# additions/sqrt(r) with seeded bootstrap intervals, and prints a deterministic JSON last line.
import json, math, os, random, statistics, sys
RULES=["none","2cycle","hist4","hist8","look4","s128_2cycle","s256_2cycle"]
def add(P,Q,a,p):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P;x2,y2=Q
    if x1==x2:
        if (y1+y2)%p==0: return None
        l=(3*x1*x1+a)*pow(2*y1,-1,p)%p
    else: l=(y2-y1)*pow(x2-x1,-1,p)%p
    x3=(l*l-x1-x2)%p
    return (x3,(l*(x1-x3)-y1)%p)
def mul(k,P,a,p):
    R=None
    while k:
        if k&1: R=add(R,P,a,p)
        P=add(P,P,a,p);k>>=1
    return R
def is_prime(n):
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
here=os.path.dirname(os.path.abspath(__file__))
D=json.load(open(os.path.join(here,"data.json")))
CAP=60.0
verified=0; bad=0; curves_ok=0
cells={}
for bits,cs in D["curves"].items():
    for ci,c in enumerate(cs):
        p,a,b,r=c["p"],c["a"],c["b"],c["r"];P=tuple(c["P"])
        assert is_prime(p) and is_prime(r) and (4*a**3+27*b*b)%p!=0
        assert P[1]**2%p==(P[0]**3+a*P[0]+b)%p
        assert mul(r,P,a,p) is None and r>4*math.isqrt(p)+4   # prime r, [r]P=O => order r, group order r by Hasse
        curves_ok+=1
        for rule,rows in D["runs"][bits][str(ci)].items():
            for ti,(found,n,adds) in enumerate(rows):
                Q=tuple(c["targets"][ti]["Q"])
                if found:
                    if mul(n%r,P,a,p)==Q: verified+=1
                    else: bad+=1
                    cv=adds/math.sqrt(r)
                else: cv=CAP
                cells.setdefault((bits,rule),[]).append((min(cv,CAP),found))
def med(v): return statistics.median(v)
def boot(v,seed):
    rg=random.Random(seed);n=len(v);m=[]
    for _ in range(2000):
        m.append(med([v[rg.randrange(n)] for _ in range(n)]))
    m.sort();return m[49],m[1949]
out={}
target=1.25/math.sqrt(2)
for bits in ("28","32","36"):
    for rule in RULES:
        v=[x for x,_ in cells[(bits,rule)]]; fl=sum(1 for _,f in cells[(bits,rule)] if not f)
        lo,hi=boot(v,int(bits)*7+RULES.index(rule))
        out[(bits,rule)]=(len(v),med(v),lo,hi,fl/len(v))
        print("%s bit %-12s n=%d median c=%6.3f CI[%6.3f,%6.3f] fail=%.3f"%(bits,rule,len(v),med(v),lo,hi,fl/len(v)))
best36=min(RULES,key=lambda r:out[("36",r)][1])
within=[r for r in RULES if abs(out[("36",r)][1]-target)<=0.2*target]
res={"curves_ok":curves_ok,"verified":verified,"bad":bad,"cells":len(out),"min_solves_per_cell":min(o[0] for o in out.values()),
     "best_rule_36":best36,"within20_of_1.25_over_sqrt2_at_36":within,"fail_rate_36":{r:round(out[("36",r)][4],3) for r in RULES}}
print(json.dumps(res,separators=(",",":"),sort_keys=True))

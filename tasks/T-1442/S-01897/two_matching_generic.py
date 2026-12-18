"""Generic identity and content test for the five charts of a pair of chord matchings."""
from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import comb, gcd
import json


def add(*terms):
    p=Counter()
    for t in terms: p.update(t)
    return {i:c for i,c in p.items() if c}


def neg(t): return {i:-c for i,c in t.items()}
def sub(s,t): return add(s,neg(t))


def mul(s,t):
    p=Counter()
    for (a,b),c in s.items():
        for (u,v),d in t.items(): p[a+u,b+v]+=c*d
    return {i:c for i,c in p.items() if c}


def contents(t): return reduce(gcd,t.values(),0)


def primes(n):
    n=abs(n)
    div=2
    while div*div<=n:
        if n%div==0:
            yield div
            while n%div==0:n//=div
        div+=1
    if n>1:yield n


def matchings(remaining):
    if not remaining:
        yield ()
        return
    for j in range(1,len(remaining)):
        for rest in matchings(remaining[1:j]+remaining[j+1:]):
            yield ((remaining[0],remaining[j]),)+rest


def charts():
    z,o,a,b={}, {(0,0):1}, {(1,0):1}, {(0,1):1}
    inf=(o,z)
    affine=lambda p:(p,o)
    frame=[inf,affine(z),affine(o)]
    cyc=add(mul(a,a),neg(a),o)
    return {
        "same_shared":frame+[affine(neg(o)),affine(a),affine(neg(a)),affine(b)],
        "same_cycle":frame+[affine(cyc),affine(a),(cyc,a),affine(b)],
        "different_shared":[inf,affine(z),affine(a),affine(b),affine(o),affine(mul(a,b)),(o,a)],
        "different_four_cycle":frame+[affine(a),affine(b),(a,b),(mul(a,sub(b,o)),sub(b,a))],
        "different_long_path":frame+[affine(a),affine(b),(a,b),
            (mul(b,sub(a,b)),add(a,b,neg(o),neg(mul(b,b))))]
    }


def chart_certificate(points):
    chords={}
    possible=set()
    exclusions=set()
    for i,j in combinations(range(7),2):
        x,y=points[i]
        u,v=points[j]
        h=contents(sub(mul(x,v),mul(y,u)))
        assert h
        exclusions.update(primes(h))
        chords[i,j]=(mul(x,u),neg(add(mul(x,v),mul(y,u))),mul(y,v))
    data=[]
    counts=Counter()
    for i in range(7):
        row=[]
        for pairing in matchings(tuple(j for j in range(7) if i!=j)):
            u,v,w=(chords[e] for e in pairing)
            det=add(*(mul(u[k],sub(mul(v[(k+1)%3],w[(k+2)%3]),
                                     mul(v[(k+2)%3],w[(k+1)%3]))) for k in range(3)))
            h=contents(det)
            counts[h]+=1
            possible.update(primes(h))
            code=" ".join(f"{i}{j}" for i,j in pairing)
            row.append((h,code))
        data.append(row)
    def pattern(p):
        rows=[[code for h,code in row if h==0 or (p and h%p==0)] for row in data]
        return {"r":list(map(len,rows)),"witnesses":{i:v for i,v in enumerate(rows) if v}}
    return {"contents":dict(sorted(counts.items())), "collapsed_primes":sorted(exclusions),
            "characteristic_zero":pattern(0),
            "exceptional":{p:pattern(p) for p in sorted(possible-exclusions)}}


def main():
    results={name:chart_certificate(pts) for name,pts in charts().items()}
    chart_denoms={"same_shared":16,"same_cycle":12,"different_shared":4,
                  "different_four_cycle":8,"different_long_path":2}
    prime_union=sorted({p for data in results.values()
                        for p in [*data["exceptional"],*data["collapsed_primes"]]})
    leading={}
    for p in (0,*prime_union):
        rates=Counter()
        for name,data in results.items():
            if p in data["collapsed_primes"]: continue
            r=data["exceptional"].get(p,data["characteristic_zero"])["r"]
            profile="".join(map(str,sorted(r)))
            rates[profile]+=Fraction(1,chart_denoms[name]*comb(sum(r),2))
        leading[p]={k:str(v) for k,v in sorted(rates.items())}
    return {"charts":results,"leading_raw_count_divided_by_Gq2":leading}


if __name__=="__main__":
    print(json.dumps(main(),indent=2))

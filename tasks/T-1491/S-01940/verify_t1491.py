#!/usr/bin/env python3
"""T-1491 stdlib verifier: rebuild the canonical GLV representative and both leak
histograms for every prime r=1 mod 3, 7<=r<5000; recheck all summary fields."""
import json,math
from collections import Counter

def sieve(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for p in range(2,math.isqrt(n)+1):
        if s[p]: s[p*p:n+1:p]=b'\x00'*(((n-p*p)//p)+1)
    return [i for i in range(n+1) if s[i]]

def root(r):
    for g in range(2,r):
        x=pow(g,(r-1)//3,r)
        if x!=1: return x
    raise RuntimeError

def reps(r,lam):
    B=max(3,2*math.isqrt(r)+3)
    while True:
        best={}
        for a in range(-B,B+1):
            for b in range(-B,B+1):
                n=(a+b*lam)%r
                key=(a*a-a*b+b*b,max(abs(a),abs(b)),a,b)
                if n not in best or key<best[n]: best[n]=key
        if len(best)==r and max(v[0] for v in best.values())*4 <= 3*B*B:
            return {n:v[2:] for n,v in best.items()},B
        B+=max(4,B//4)

def sat_T(m):
    T=0
    while (T+1)*(T+2)//2+1<m: T+=1
    return T

def main():
    D=json.load(open('t1491_results.json')); rs=[q for q in sieve(5000) if q>=7 and q%3==1]
    assert D['nprimes']==len(rs)==330 and [x['r'] for x in D['rows']]==rs and rs[0]==7 and rs[-1]==4999
    core={'7':'2/7','13':'8/13','19':'10/19'}
    for row in D['rows']:
        r=row['r']; lam=root(r); rp,B=reps(r,lam)
        assert row['lambda']==lam and row['B']==B
        h1=Counter((abs(a).bit_count(),abs(b).bit_count()) for a,b in rp.values())
        h2=Counter(abs(a).bit_count()+abs(b).bit_count() for a,b in rp.values())
        assert row['hist1']=={str(k):v for k,v in sorted(h1.items())}
        assert row['hist2']=={str(k):v for k,v in sorted(h2.items())}
        assert row['distinct1']==len(h1) and row['distinct2']==len(h2)
        m1=max(h1.values()); m2=max(h2.values())
        assert row['maxfiber1']==m1 and row['maxfiber2']==m2
        assert row['frac1']==f'{m1}/{r}' and row['frac2']==f'{m2}/{r}'
        assert row['satT1']==sat_T(m1) and row['satT2']==sat_T(m2)
        if str(r) in core: assert row['frac1']==core[str(r)]
    print(json.dumps({'ok':True,'primes':len(rs),'core':'2/7,8/13,10/19','all_recomputed':True},separators=(',',':')))
if __name__=='__main__': main()

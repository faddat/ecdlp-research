#!/usr/bin/env python3
"""T-1480 stdlib verifier: rebuild minimal-norm GLV reps/leak histograms,
verify exact posterior DP values and canonical optimal trees, and compare no-leak Shoup."""
import json,math
from fractions import Fraction
from collections import Counter
RS=[7,11,13,17,19]; LAM={7:2,13:3,19:7}; TMAX=4

def best_rep(r,n,lam):
    B=int(math.isqrt(4*r))+4; best=None
    for a in range(-B,B+1):
        for b in range(-B,B+1):
            if (a+b*lam)%r==n:
                key=(a*a-a*b+b*b,max(abs(a),abs(b)),a,b)
                if best is None or key<best: best=key
    assert best is not None
    return best[2],best[3]

def expected_hist(r):
    if r in LAM:
        lam=LAM[r]; reps={n:best_rep(r,n,lam) for n in range(r)}
        return Counter((abs(a).bit_count(),abs(b).bit_count()) for a,b in reps.values()),'GLV_min_norm'
    return Counter((n.bit_count(),0) for n in range(r)),'degenerate_scalar_popcount'

def main():
    D=json.load(open('t1480_results.json')); assert D['rs']==RS and D['Tmax']==TMAX
    total=0
    for r,cell in zip(RS,D['cells']):
        assert cell['r']==r
        hist,typ=expected_hist(r); assert typ==cell['type']
        hd={str(k):v for k,v in sorted(hist.items())}; assert hd==cell['hist']
        # also verify GLV equations for representatives
        if r in LAM:
            for n in range(r):
                a,b=best_rep(r,n,LAM[r]); assert (a+b*LAM[r])%r==n
        if r in LAM: assert cell['lambda']==LAM[r]
        for T in range(TMAX+1):
            N=(T+1)*(T+2)//2
            solved=sum(min(v,N+1) for v in hist.values())
            assert cell[f'T{T}']['N']==N and cell[f'T{T}']['solved']==solved
            assert cell[f'T{T}']['prob']==str(Fraction(solved,r))
            # canonical tree for each leak bucket
            for kstr,tr in cell['trees'][str(T)].items():
                b=tr['bucket']; m=len(b); q=min(N,m-1) if m>1 else 0
                assert tr['queries']==b[:q] and tr['guess_if_all_no']==(b[q] if m else None)
                assert q+1==min(m,N+1) or m==0
            # no-leak Shoup count
            assert cell['no_leak_T'][str(T)]==str(Fraction(min(r,N+1),r))
            total+=1
    print(json.dumps({'ok':True,'rs':len(RS),'cells':total,'glv_rs':len(LAM)},separators=(',',':')))
if __name__=='__main__': main()

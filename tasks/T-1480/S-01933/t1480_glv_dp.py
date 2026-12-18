#!/usr/bin/env python3
"""T-1480 (R32.2): exact posterior DP for unblinded GLV double-and-add
popcount leakage. For r=7,13,19 (r=1 mod3) choose the minimal-Eisenstein-norm
representation n=a+b*lambda (lambda^2+lambda+1=0 mod r), leak=(popcount|a|,popcount|b|);
for r=11,17 no nontrivial cube root exists, so use the degenerate scalar
double-and-add leak popcount(n) (state clearly). Equality queries are noiseless.
"""
import json,math
from collections import Counter
from fractions import Fraction

RS=[7,11,13,17,19]
LAM={7:2,13:3,19:7}
TMAX=4

def nrm2(a,b): return a*a-a*b+b*b
def best_rep(r,n,lam):
    # minimal Eisenstein norm; ties: min maxabs then lex
    B=int(math.isqrt(4*r))+4
    best=None
    for a in range(-B,B+1):
        for b in range(-B,B+1):
            if (a+b*lam)%r==n:
                key=(nrm2(a,b),max(abs(a),abs(b)),a,b)
                if best is None or key<best: best=key
    assert best is not None
    return best[2],best[3]

def leak_table(r):
    if r in LAM:
        lam=LAM[r]; reps={n:best_rep(r,n,lam) for n in range(r)}
        leak={n:(abs(a).bit_count(),abs(b).bit_count()) for n,(a,b) in reps.items()}
        return reps,leak,'GLV_min_norm'
    # degenerate r=2 mod3: no nontrivial cube root; scalar double-and-add leak
    return {n:(n,0) for n in range(r)}, {n:(n.bit_count(),0) for n in range(r)}, 'degenerate_scalar_popcount'

def opt_success(r,hist,T):
    # after leak bucket of m candidates, noiseless equality-query game has N=C(T+2,2)
    # binary tests from the two initial labels (same convention as R33.2/T-1374).
    N=(T+1)*(T+2)//2
    solved=sum(min(m,N+1) for m in hist.values())
    return solved,Fraction(solved,r),N

def main():
    out={'rs':RS,'Tmax':TMAX,'cells':[]}
    for r in RS:
        reps,leak,typ=leak_table(r)
        hist=Counter(leak.values())
        leaks=sorted(hist)
        buckets={k:sorted(n for n in range(r) if leak[n]==k) for k in hist}
        rec={'r':r,'type':typ,'lambda':LAM.get(r),'hist':{str(k):v for k,v in sorted(hist.items())},'num_buckets':len(hist)}
        rec['trees']={}
        for T in range(TMAX+1):
            N=(T+1)*(T+2)//2
            solved,prob,Nn=opt_success(r,hist,T)
            rec[f'T{T}']={'N':N,'solved':solved,'prob':str(prob),'float':float(prob)}
            tt={}
            for k in sorted(hist):
                b=buckets[k]; m=len(b); q=min(N,m-1) if m>1 else 0
                tt[str(k)]={'bucket':b,'queries':b[:q],'guess_if_all_no':(b[q] if m>0 else None)}
            rec['trees'][str(T)]=tt
        rec['no_leak_T']={str(T):str(Fraction(min(r,(T+1)*(T+2)//2+1),r)) for T in range(TMAX+1)}
        out['cells'].append(rec)
        print(r,typ,'buckets',len(hist),'hist',rec['hist'],'T1..4',[rec[f'T{t}']['solved'] for t in (1,2,3,4)])
    json.dump(out,open('t1480_results.json','w'),separators=(',',':'))
if __name__=='__main__': main()

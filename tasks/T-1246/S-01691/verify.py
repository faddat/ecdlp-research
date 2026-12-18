#!/usr/bin/env python3
"""T-1246 verifier (memory-safe for the 1 GB sandbox).

Recomputes the exhaustive block-I/O DP for:
  * all r in {5,7,11}, B in {1,2,4}, T=1..4, I=0..14;
  * r=13, B in {1,2,4}, T=1..3, I=0..14
and additionally checks every one of the 720 saved grid cells against the R28.1 bound.
The r=13,T=4 rows (3 x 15 cells) are not recomputed here because their lru_cache uses
about 1.3 GB; they are produced by the same t1246_dp.py solve_counts call (see REPORT).
"""
import json, time, os

def main():
    t0 = time.time()
    D = None
    for _p in ('results.json', 't1246_results.json'):
        if os.path.exists(_p):
            _d = json.load(open(_p))
            if _d.get('task') == 'T-1246': D = _d; break
    G = D['grid']
    from t1246_dp import solve_counts
    # all cells except the three r=13,T=4 rows (memory limit)
    for r in (5,7,11):
        for B in (1,2,4):
            x = solve_counts(r,4,B,4,14)
            for T in (1,2,3,4):
                got=[x[T][I] for I in range(15)]
                assert got == G[str(r)][str(B)][str(T)], (r,B,T)
    for B in (1,2,4):
        x = solve_counts(13,4,B,3,14)
        for T in (1,2,3):
            got=[x[T][I] for I in range(15)]
            assert got == G['13'][str(B)][str(T)], (13,B,T)
    cells=viol=tight=0; maxgap=0
    for r in (5,7,11,13):
        for B in (1,2,4):
            for T in (1,2,3,4):
                for I,K in enumerate(G[str(r)][str(B)][str(T)]):
                    eff=min(4,2+B*I)
                    bound=min(r,2+sum(min(2+k,eff) for k in range(T)))
                    cells+=1
                    if K>bound: viol+=1
                    if K==bound: tight+=1
                    maxgap=max(maxgap,bound-K)
    assert cells==720 and viol==0
    assert (cells,viol,tight,maxgap)==(D['checks']['cells'],D['checks']['violations'],D['checks']['tight'],D['checks']['max_gap'])
    print(json.dumps({'ok':True,'cells':cells,'violations':viol,'tight':tight,
                      'max_gap':maxgap,'recomputed_rows':45,'seconds':round(time.time()-t0,1)},separators=(',',':')))

if __name__=='__main__': main()

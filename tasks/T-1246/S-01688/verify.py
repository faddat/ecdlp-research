#!/usr/bin/env python3
"""T-1246 verifier: recompute full small-r block-I/O DP and check the R28.1 bound."""
import json, time, sys, math
from fractions import Fraction
try:
    from multiprocessing import Pool
except Exception:
    Pool = None

def work(arg):
    r, B = arg
    from t1246_dp import solve_counts
    x = solve_counts(r, 4, B, 4, 14)
    return (r, B, {str(T): [x[T][I] for I in range(15)] for T in range(1, 5)})

def main():
    t0 = time.time()
    import os
    rp = 'results.json' if os.path.exists('results.json') else 't1246_results.json'
    D = json.load(open(rp))
    G = D['grid']
    assert D['M'] == 4 and D['block_sizes'] == [1,2,4]
    tasks = [(r,B) for r in (5,7,11,13) for B in (1,2,4)]
    if Pool is not None:
        try:
            with Pool(3) as pool:
                res = pool.map(work, tasks)
        except Exception:
            res = [work(t) for t in tasks]
    else:
        res = [work(t) for t in tasks]
    for r,B,tab in res:
        assert tab == G[str(r)][str(B)], (r,B)
    cells = viol = tight = 0; maxgap = 0
    for r in (5,7,11,13):
        for B in (1,2,4):
            for T in (1,2,3,4):
                arr = G[str(r)][str(B)][str(T)]
                assert len(arr)==15
                for I,K in enumerate(arr):
                    eff = min(4, 2 + B*I)
                    bound = min(r, 2 + sum(min(2+k, eff) for k in range(T)))
                    cells += 1
                    if K > bound: viol += 1
                    if K == bound: tight += 1
                    maxgap = max(maxgap, bound-K)
    assert cells == 720 and viol == 0
    assert (cells, viol, tight, maxgap) == (D['checks']['cells'], D['checks']['violations'], D['checks']['tight'], D['checks']['max_gap'])
    print(json.dumps({'ok': True, 'cells': cells, 'violations': viol, 'tight': tight,
                      'max_gap': maxgap, 'seconds': round(time.time()-t0,1)}, separators=(',',':')))

if __name__ == '__main__':
    main()

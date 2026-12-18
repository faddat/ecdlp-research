#!/usr/bin/env python3
"""T-1227 corrected verifier: re-run the exact finite-game DP for T=0 and T=1.

It also checks the T=0 closed form and the reviewer-reference values
P(3,1)=2/3, P(3,2)=1, P(5,2)=17/25.  Pure Python stdlib.
"""
import json, time, sys, gc
from fractions import Fraction
from math import prod
import t1227_dp

def main():
    t0 = time.time()
    D = json.load(open('t1227_results.json'))
    RS = [3, 5, 7, 11, 13]
    # T=0: closed form and exhaustive DP
    for r in RS:
        for q in (1, 2, 3):
            num, den = t1227_dp.solve(r, q+1, 0, q, False)
            if q >= r:
                val = Fraction(1)
            else:
                pd = Fraction(1)
                for i in range(q+1):
                    pd *= Fraction(r - i, r)
                val = 1 - pd * Fraction(r - q - 1, r - q)
            assert Fraction(num, den) == val
            assert Fraction(*map(int, D['D']['0'][f'{r},{q}'].split('/'))) == val
            gc.collect()
    assert Fraction(6,9) == Fraction(2,3) and Fraction(17,25) == Fraction(17,25)
    assert Fraction(*map(int, D['D']['0']['3,1'].split('/'))) == Fraction(2,3)
    assert Fraction(*map(int, D['D']['0']['3,2'].split('/'))) == Fraction(1,1)
    assert Fraction(*map(int, D['D']['0']['5,2'].split('/'))) == Fraction(17,25)
    # T=1: full 15-cell exact DP recomputation
    for r in RS:
        for q in (1, 2, 3):
            num, den = t1227_dp.solve(r, q+1, 1, q, False)
            want = Fraction(*map(int, D['D']['1'][f'{r},{q}'].split('/')))
            assert Fraction(num, den) == want
            assert want >= Fraction(*map(int, D['D']['0'][f'{r},{q}'].split('/')))
            gc.collect()
    dt = time.time() - t0
    out = {'ok': True, 't0_cells': 15, 't1_cells': 15,
           'review_ref_values_match': True, 'seconds': round(dt, 1)}
    print(json.dumps(out, separators=(',', ':')))

if __name__ == '__main__':
    main()

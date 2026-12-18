#!/usr/bin/env python3
"""T-1504 stdlib verifier: recompute the exact u=x^3 conflict census for all
12 new curves, assert conflict count r-1, every conflicting fiber 6 lifts 3+3,
and exact admissible-pair counts."""
import json
from t1504_census import CURVES, OLD_P, OLD_R
from review_S01891_T1433_verify import analyze

def main():
    D=json.load(open('t1504_results.json')); assert len(D['curves'])==12
    assert len(CURVES)==12 and len({c[2] for c in CURVES})==12
    assert all(c[0] not in OLD_P and c[2] not in OLD_R and 1000<=c[2]<=5000 for c in CURVES)
    for i,row in enumerate(D['curves']):
        p,b,r=row['p'],row['b'],row['r']; assert (p,b,r)==CURVES[i]
        fresh=analyze(p,b,r)
        assert fresh==row
        assert row['conflicting_triples']==r-1
        m=(r-1)//6
        assert row['fiber_size_histogram']['6']==10*m
        assert 3*row['fiber_size_histogram']['3']+6*row['fiber_size_histogram']['6']==row['pairs']
        assert row['nonconflicting_size6_fibers']==4*m
        assert row['pairs']==(r-1)*(r-3)//2
    print(json.dumps({'ok':True,'new_curves':12,'all_conflicts_r_minus_1':True,'all_conflicting_fibers_3_3':True,'counterexamples':0},separators=(',',':')))
if __name__=='__main__': main()

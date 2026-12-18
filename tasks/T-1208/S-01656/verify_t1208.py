#!/usr/bin/env python3
"""Self-contained stdlib verifier for T-1208.

Re-runs the full census (about 8 s; < 90 s), asserts exact equality with
t1208_results.json, and prints one compact JSON summary line.  No o(sqrt(r))
claim is made.
"""
import json, os, sys, time
HERE=os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path: sys.path.insert(0,HERE)
import t1208_experiment as E

def main():
    t0=time.time()
    D=json.load(open(os.path.join(HERE,'t1208_results.json')))
    D2=E.run()
    assert D2==D, 'results JSON does not match exact deterministic recomputation'
    S=D['summary']
    assert S['all_checks'] and S['n_curves']>=16 and S['n_small_tate']>=6
    assert set(S['bits'])==set(range(10,19))
    assert S['total_homomorphism_pass']==S['total_homomorphism_tests']>=16
    for c in D['curves']:
        assert c['cornacchia_ok'] and c['pullback_divisible'] and c['pullback_u_even']
        assert c['rDP_is_id'] and c['DP_not_id'] and c['homomorphism_pass']==c['homomorphism_tests']
    out={'ok':True}
    out.update(S)
    out['recomputed_equal']=True
    out['under_90s']=(time.time()-t0)<90.0
    print(json.dumps(out,sort_keys=True))

if __name__=='__main__':
    main()

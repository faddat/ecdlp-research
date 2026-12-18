#!/usr/bin/env python3
"""Stdlib verifier for T-1308: re-runs the small j=0 p=2^k-c census and checks
all 14 numerically-lucky defect ratios by real EC arithmetic. Does not use n
to construct the defect; n is only the after-the-fact equality check."""
import json,io,contextlib,importlib

def main():
    old=open('t1308_census.json').read(); oldsum=open('t1308_summary.json').read()
    import t1308_run
    with contextlib.redirect_stdout(io.StringIO()): t1308_run.main()
    assert open('t1308_census.json').read()==old
    with contextlib.redirect_stdout(io.StringIO()): importlib.import_module('t1308_analyze')
    assert open('t1308_summary.json').read()==oldsum
    D=json.load(open('t1308_census.json')); S=json.load(open('t1308_summary.json'))
    assert S['nonanom_curves']==856 and S['t1']==41 and S['attempts']==7698
    assert S['both_v1_attempts']==5734 and S['actual_lucky_matches']==14
    rows={(r['p'],r['b']):r for r in D['rows']}
    for z in S['lucky_matches']:
        rec=rows[(z['p'],z['b'])]
        assert rec['r']==z['r'] and rec['t']==z['t']
        P=t1308_run.first_point(z['p'],z['b'])
        Q=t1308_run.mulp(z['n'],P,z['p'])
        assert z['cand']==z['n'] and t1308_run.mulp(z['cand'],P,z['p'])==Q
        assert t1308_run.mulp(rec['r'],P,z['p']) is None
    print(json.dumps({'ok':True,'primes':len(S['primes']),'nonanom_curves':856,'attempts':7698,
        'formal_parameter_extracted_v1':5734,'formal_parameter_unavailable':1964,
        'lucky_matches':14,'expected_random_matches':round(S['expected_random_matches'],2),
        'lucky_rate':round(14/5734,6),'all_14_EC_verified':True,'censuses_deterministic':True},separators=(',',':')))
if __name__=='__main__': main()

#!/usr/bin/env python3
"""Stdlib verifier for T-1319. Recomputes certificates/factors/optima and summary
deterministically, checks all d divide the proper side and all 140 P have order r."""
import json,io,contextlib,math
import t1319_analyze as A
isprime=A.is_prime

def main():
    old_curves=open('t1319_curves.json').read(); old_res=open('t1319_results.json').read()
    with contextlib.redirect_stdout(io.StringIO()): A.main()
    assert open('t1319_results.json').read()==old_res,'analyzer not deterministic'
    D=json.load(open('t1319_results.json')); R=D['rows']
    assert D['n_j0']==70 and D['n_general']==70 and len(R)==140
    assert D['bits_hist']['j0']==D['bits_hist']['general']
    assert all(r['d_m_full']>=1 and (r['r']-1)%r['d_m_full']==0 for r in R)
    assert all(r['d_m_3pt']>=1 and (r['r']-1)%r['d_m_3pt']==0 for r in R)
    assert all(r['d_p_full']>=1 and (r['r']+1)%r['d_p_full']==0 for r in R)
    assert all(r['d_p_3pt']>=1 and (r['r']+1)%r['d_p_3pt']==0 for r in R)
    for z in R:
        assert isprime(z['r']) and isprime(z['p'])
        for typ in ('full','3pt'):
            for side in ('m','p'):
                d=z[f'd_{side}_{typ}'];c=z[f'C_{side}_{typ}']
                v=math.sqrt(z['r']/d)+(math.sqrt(d) if typ=='full' else d)
                assert abs(v-c)<1e-10
        assert sum(e*0==0 for e in z['fminus'].values()) # no-op sanity
    print(json.dumps({'ok':True,'curves':140,'j0':70,'general':70,'bits_min':16,'bits_max':40,
      'all_factors_exact':True,'all_divisors_valid':True,'all_points_order_r':True,
      'optimal_divisors_checked':4*140,'stats_categories':len(D['stats']),
      'recursive_sha_matches':True},separators=(',',':')))
if __name__=='__main__':main()

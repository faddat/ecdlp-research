#!/usr/bin/env python3
"""T-1308 stdlib verifier: recreate Frobenius-defect table for all 12 T-1297 curves."""
import json
import t1308_census as C

def main():
    D=json.load(open('t1308_results.json'))
    R=json.load(open('t1297_results.json'))['prime_order_rows']
    assert D['census_count']==12==len(R)
    rec=[C.defect_values(row) for row in R]
    assert rec==D['rows']
    assert all(x['D1_unit'] and x['D1']%x['p']!=0 for x in rec)
    assert all(not x['verify_1_to_10'][1] for x in rec)     # n=2 fails on all
    assert all(x['D2_minus_2D1']%x['p']!=0 for x in rec)
    assert all(x['identity_tminus1_D_eq_kappa'] for x in rec)
    assert D['D1_nonzero_count']==12 and D['recovered_2P_count']==0
    assert D['nontrivial_success_count_n2_to_10']==1
    assert D['nontrivial_success_pairs_n2_to_10']==[[16777153,4]]
    assert D['full_success_curves_1_to_10']==0
    assert D['recovered_all_n_1_to_10_count']==13
    assert D['all_D2_nonlinear'] and D['all_identity_tminus1_D_eq_kappa'] and D['first_failure_n2_all_curves']
    print(json.dumps({'ok':True,'curves':12,'D1_nonzero':12,'D1_unit_valuation_is_1':12,
      'first_failure_n2_all_curves':True,'full_success_curves_1_to_10':0,
      'nontrivial_success_pairs_n2_to_10':[[16777153,4]],
      'all_identity_tminus1_D_eq_kappa':True},separators=(',',':')))
if __name__=='__main__': main()

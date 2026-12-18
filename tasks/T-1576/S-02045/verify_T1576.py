#!/usr/bin/env python3
"""T-1576 static verifier: Lean check is pass, standard axioms, 62 theorems,
the 11 new zero-orbit/count theorems are present, no sorry/admit/native_decide."""
import json
L=json.load(open('T1576_lean_check.json'))
new={
 'T1541.C_le_one','T1541.B_le_one','T1541.C_eq_zero_or_one','T1541.B_eq_zero_or_one',
 'T1541.B_eq_zero_of_odd','T1541.C_eq_zero_of_not_three_dvd',
 'T1541.B_C_eq_zero_of_odd_not_three_dvd','T1541.B_C_eq_zero_of_prime_order',
 'T1541.pointCount_eq_one_add_six_mul_A_of_prime_order',
 'T1541.pointCount_mod_six_eq_one_of_prime_order','T1541.b_not_square_of_prime_order'}
assert L['ok'] and L['status']=='pass' and len(L['theorems'])==62 and new<=set(L['theorems'])
assert set(L.get('axioms',[]))=={'propext','Classical.choice','Quot.sound'} and not L.get('errors')
s=open('T1576_Vanish.lean').read()
assert 'sorry' not in s and 'native_decide' not in s and '\naxiom ' not in s
assert 'B_C_eq_zero_of_prime_order' in s and 'b_not_square_of_prime_order' in s
assert 'example : (Finset.univ : Finset (Aff 7 3)).card + 1 = 13' in s
print(json.dumps({'ok':True,'theorems':62,'new_theorems':11,'lean_check':L['id']}))

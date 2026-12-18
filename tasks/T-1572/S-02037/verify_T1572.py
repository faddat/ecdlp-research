#!/usr/bin/env python3
import json
L=json.load(open('T1572_lean_check.json'))
new={'T1541.neg_val_of_ne_zero','T1541.val_ne_zero_of_ne_zero','T1541.lowerY_or_neg','T1541.lowerY_neg_iff','T1541.lowerY_ne_neg','T1541.orbit_x_eq_zero_of_x_eq_zero','T1541.exists_canonicalFor','T1541.exists_rot_of_mem_orbit','T1541.canonicalFor_unique_of_x_ne_zero','T1541.canonicalFor_unique_of_x_eq_zero','T1541.canonicalFor_unique','T1541.existsUnique_canonicalFor','T1541.beta_mul_eq_self_iff','T1541.orbit_card_two_iff','T1541.orbit_card_three_iff','T1541.orbit_card_six_iff','T1541.exceptional_iff_orbit_not_six'}
assert L['ok'] and len(L['theorems'])==54 and new<=set(L['theorems'])
assert set(L.get('axioms',[]))=={'propext','Classical.choice','Quot.sound'} and not L.get('errors')
s=open('T1572_Canonical.lean').read()
assert 'sorry' not in s and 'native_decide' not in s and 'axiom ' not in s
assert 'existsUnique_canonicalFor' in s and 'exceptional_iff_orbit_not_six' in s
print(json.dumps({'ok':True,'theorems':54,'new_theorems':17,'lean_check':L['id']}))

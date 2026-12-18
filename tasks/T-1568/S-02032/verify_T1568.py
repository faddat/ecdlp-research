#!/usr/bin/env python3
import json
L=json.load(open('T1568_lean_check.json'))
new={'T1541.mem_uFiber','T1541.uFiber_eq_orbit','T1541.uFiber_card_cases','T1541.affine_card_eq_sum_uFiber','T1541.sum_ite_const','T1541.affine_card_orbit_count','T1541.yZero_mem_iff_fiber_three','T1541.yZeroPoints_card_eq_three_B','T1541.xZero_mem_iff_fiber_two','T1541.xZeroPoints_card_eq_two_C','T1541.pointCount_orbit_count','T1541.pointCount_congruence','T1541.B_eq_yZero_div_three','T1541.C_eq_xZero_div_two'}
assert L['ok'] and len(L['theorems'])==51 and new<=set(L['theorems'])
assert set(L.get('axioms',[]))=={'propext','Classical.choice','Quot.sound'} and not L.get('errors')
s=open('T1568_OrbitCount.lean').read()
assert 'sorry' not in s and 'native_decide' not in s and 'axiom ' not in s
assert 'pointCount_orbit_count' in s and 'pointCount_congruence' in s
assert 'B_eq_yZero_div_three' in s and 'C_eq_xZero_div_two' in s
print(json.dumps({'ok':True,'theorems':51,'new_theorems':14,'lean_check':L['id']}))

#!/usr/bin/env python3
import json
L=json.load(open('T1541_lean_check.json'))
need={'T1541.phi_apply_three','T1541.u_eq_iff_mem_orbit','T1541.orbit_card_six','T1541.orbit_card_three','T1541.orbit_card_two','T1541.orbit_card_of_x_mul_y_ne_zero','T1541.uProj_eq_none_iff'}
assert L['ok'] and len(L['theorems'])==37 and need<=set(L['theorems'])
assert set(L.get('axioms',[]))=={'propext','Classical.choice','Quot.sound'}
assert not L.get('errors')
src=open('T1541_G6Orbits.lean').read()
assert 'sorry' not in src and 'native_decide' not in src and 'axiom ' not in src
print(json.dumps({'ok':True,'theorems':len(L['theorems']),'lean_check':L['id']}))

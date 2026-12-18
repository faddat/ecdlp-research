#!/usr/bin/env python3
import json
L=json.load(open('T1555_lean_check.json'))
need={'T1555.sqRoots_card_eq','T1555.cubeRoots_card_eq','T1555.affineFiber_card_formula','T1555.affineFiber_card_cases','T1555.cube_map_bijective_of_p_mod_two','T1555.cube_eq_one_of_p_mod_two'}
assert L['ok'] and len(L['theorems'])==22 and need<=set(L['theorems'])
assert set(L.get('axioms',[]))=={'propext','Classical.choice','Quot.sound'} and not L.get('errors')
src=open('T1555_FiberCard.lean').read()
assert 'sorry' not in src and 'native_decide' not in src and 'axiom ' not in src
print(json.dumps({'ok':True,'theorems':22,'lean_check':L['id']}))

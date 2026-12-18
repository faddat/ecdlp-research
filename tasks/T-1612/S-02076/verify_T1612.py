#!/usr/bin/env python3
import json,re
L=json.load(open('T1612_lean_check.json'))
need={'T1612.b_square_iff_C_eq_one','T1612.odd_order_equivalences','T1612.finite_p7_b1','T1612.finite_p7_b3'}
assert L['ok'] and len(L['theorems'])==66 and need<=set(L['theorems'])
assert set(L.get('axioms',[]))<={'propext','Classical.choice','Quot.sound'} and not L.get('errors')
s=open('T1612_Converse.lean').read()
assert re.search(r'\b(sorry|admit|native_decide|axiom)\b', s) is None
assert 'b_square_iff_C_eq_one' in s and 'odd_order_equivalences' in s
print(json.dumps({'ok':True,'theorems':66,'lean_check':L['id'],'new_results':4}))

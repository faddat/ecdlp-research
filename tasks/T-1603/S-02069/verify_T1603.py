#!/usr/bin/env python3
import json
L=json.load(open('T1603_lean_check.json'))
req={'T1603.g6_collision','T1603.g6_degenerate_iff','T1603.g6_units_card','T1603.mem_G6Units_iff','T1603.g6_isUnit'}
assert L['ok'] and len(L['theorems'])==27 and req<=set(L['theorems'])
assert set(L.get('axioms',[]))<= {'propext','Classical.choice','Quot.sound'} and not L.get('errors')
s=open('T1603_G6Collision.lean').read()
assert 'sorry' not in s and 'admit' not in s and 'native_decide' not in s and 'axiom ' not in s
assert '[Fact r.Prime]' in s and 'lam ^ 2 + lam + 1 = 0' in s and 'G6Units' in s
print(json.dumps({'ok':True,'theorems':27,'lean_check':L['id'],'new_g6_theorems':5}))

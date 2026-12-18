#!/usr/bin/env python3
import json
L=json.load(open('T1582_lean_check.json'))
need={'T1582.neg_eq_self_iff','T1582.mem_negOrbit','T1582.negOrbit_zero','T1582.negOrbit_card_eq_two','T1582.existsUnique_sign_true'}
assert L['ok'] and len(L['theorems'])==5 and need==set(L['theorems'])
assert set(L.get('axioms',[]))=={'propext','Classical.choice','Quot.sound'} and not L.get('errors')
s=open('T1582_NegOrbit.lean').read()
assert 'sorry' not in s and 'admit' not in s and 'native_decide' not in s and 'axiom ' not in s
assert 'Odd (Fintype.card G)' in s and '∃! y' in s
print(json.dumps({'ok':True,'theorems':5,'lean_check':L['id']}))

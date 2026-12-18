#!/usr/bin/env python3
import json
MOD=101
# nondegenerate numeric example
assert (5+11*37)%MOD==(99+3*37)%MOD
assert 37%MOD==(5-99)*pow((3-11)%MOD,-1,MOD)%MOD
# negation numeric example
assert (5+11*37)%MOD==(-(9+5*37))%MOD
assert 37%MOD==(-(5+9))*pow((11+5)%MOD,-1,MOD)%MOD
# degenerate example gives different residue (no collision)
assert (5+7*37)%MOD!=(99+7*37)%MOD
L=json.load(open('T1450_lean_check.json'))
assert L['ok'] and len(L['theorems'])==8
assert 'T1450.recover_unique' in L['theorems'] and 'T1450.negation_collision' in L['theorems']
assert set(L.get('axioms',[])) <= {'propext','Classical.choice','Quot.sound'}
print(json.dumps({'ok':True}))

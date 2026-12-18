#!/usr/bin/env python3
import json
L=json.load(open('T1561_lean_check.json'))
new={'T1555.affinePoints_card_eq_sum','T1555.sum_cubeRoots_chi','T1555.pointCount_fiber_sum','T1555.pointCount_character_sum'}
assert L['ok'] and len(L['theorems'])==26 and new<=set(L['theorems'])
assert set(L.get('axioms',[]))=={'propext','Classical.choice','Quot.sound'} and not L.get('errors')
s=open('T1561_PointCount.lean').read()
assert 'sorry' not in s and 'native_decide' not in s and 'axiom ' not in s
assert s.count('theorem pointCount_')==2
print(json.dumps({'ok':True,'theorems':26,'new_results':4,'lean_check':L['id']}))

#!/usr/bin/env python3
import json
L=json.load(open('T1598_lean_check.json'))
need={'T1598.lag2_signed_sum_iff','T1598.lag2_sameClass_iff','T1598.lag2_when_aligned',
      'T1598.canon_canon_of_choice','T1598.canon_negWalk_succ','T1598.negWalk_period_two_of_sameClass_two',
      'T1598.negWalk_period_two_classes','T1598.negWalk_lag2_iff','T1598.sameClass_symm'}
assert L['ok'] and L['status']=='pass' and len(L['theorems'])==9 and need==set(L['theorems'])
assert set(L.get('axioms',[])) <= {'propext','Classical.choice','Quot.sound'} and not L.get('errors')
s=open('T1598_Lag2.lean').read()
assert 'sorry' not in s and 'admit' not in s and 'native_decide' not in s and '\naxiom ' not in s
assert 'SignedJumpSum' in s and 'negWalk_period_two_of_sameClass_two' in s
print(json.dumps({'ok':True,'theorems':9,'lean_check':L['id']}))

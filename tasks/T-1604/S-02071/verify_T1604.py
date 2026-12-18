#!/usr/bin/env python3
import json
L=json.load(open('T1604_lean_check.json'))
need={'T1604.lagk_expansion','T1604.lagk_signed_sum_iff','T1604.lagk_sameClass_iff','T1604.lagk_when_aligned','T1604.lag3_signed_sum_iff','T1604.negWalk_period_k_of_sameClass','T1604.negWalk_period_k_from_return','T1604.finite_k2_example','T1604.finite_k3_example','T1604.negWalk_period_k_classes','T1598.lag2_signed_sum_iff'}
assert L['ok'] and len(L['theorems'])==21 and need<=set(L['theorems'])
assert set(L.get('axioms',[]))<={'propext','Classical.choice','Quot.sound'} and not L.get('errors')
s=open('T1604_LagK.lean').read()
assert 'sorry' not in s and 'admit' not in s and 'native_decide' not in s and 'axiom ' not in s
assert 'suffixProd' in s and 'lagk_signed_sum_iff' in s and 'negWalk_period_k_of_sameClass' in s
print(json.dumps({'ok':True,'theorems':21,'lean_check':L['id'],'new_theorems':12}))

#!/usr/bin/env python3
import json
L=json.load(open('T1642_lean_check.json'))
s=open('T1642_Counts.lean').read()
req={'T1642.closure_same_when_total_eq_one','T1642.closure_same_when_total_eq_neg_one',
     'T1642.closedSet2_card','T1642.closedSet4_card','T1642.c1_eq_one','T1642.c2_eq_one',
     'T1642.odd_signed_sum_ne_zero','T1642.no_odd_class_return'}
assert L.get('ok') is True and L.get('status')=='pass',L.get('status')
assert set(L.get('theorems',[])) >= req
assert set(L.get('axioms',[])) <= {'propext','Classical.choice','Quot.sound'}
assert not L.get('errors')
for bad in ['sorry','admit','native_decide','axiom ','macro','syntax','#eval','#print']:
    assert bad not in s,bad
print(json.dumps({'ok':True,'lean_check':L.get('id'),'theorems':len(L.get('theorems',[])),'new_T1642_theorems':sum(t.startswith('T1642.') for t in L.get('theorems',[])),'required_theorems_present':True,'axioms':L.get('axioms')}))

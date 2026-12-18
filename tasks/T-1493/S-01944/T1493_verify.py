#!/usr/bin/env python3
import json
for p,lam in [(7,2),(13,3)]:
    assert (lam*lam+lam+1)%p==0 and pow(lam,3,p)==1 and lam!=1
L=json.load(open('T1493_lean_check.json'))
need={'T1493.intertwine_vanishes','T1493.intertwine_zero_of_degree_lt','T1493.coeff_eq_zero_of_mod3_ne_zero','T1493.agreement_iff_mem_vanishingCoset'}
assert L['ok'] and need<=set(L['theorems'])
assert len(L['theorems'])==4 and set(L.get('axioms',[]))<= {'propext','Classical.choice','Quot.sound'}
print(json.dumps({'ok':True,'theorems':4,'checks':2}))

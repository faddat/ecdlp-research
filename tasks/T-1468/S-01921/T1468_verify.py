#!/usr/bin/env python3
import json
# numeric roots and distinct orbits in ZMod 7, 13
for r,lam in [(7,2),(13,3)]:
    assert (lam*lam+lam+1)%r==0
    assert len({1,lam,lam*lam})==3
    assert len({pow(lam,i,r) for i in range(3)}|{(-pow(lam,i,r))%r for i in range(3)})==6
L=json.load(open('T1468_lean_check.json'))
need={'T1468.lambda_cube','T1468.lambda_ne_one','T1468.lambda_sq_ne_one','T1468.lambda_sq_ne_lambda','T1468.orbit3_nodup','T1468.orbit3_card','T1468.cube_eq_one_of_mem_G3','T1468.disjoint_G3_image_neg','T1468.orbit6_card'}
assert L['ok'] and need<=set(L['theorems'])
assert set(L.get('axioms',[]))<={'propext','Classical.choice','Quot.sound'}
print(json.dumps({'ok':True}))

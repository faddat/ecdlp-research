#!/usr/bin/env python3
import json
M=101
def holds(a,b,ap,bp,n): return (a+b*n-ap-bp*n)%M==0
# Lnon at n=37
assert all(holds(*e,37) for e in [(5,11,99,3),(1,2,28,4)])
assert 37%M==(5-99)*pow((3-11)%M,-1,M)%M
# Lall: all n satisfy all degenerate equations
for n in range(M): assert all(holds(*e,n) for e in [(5,7,5,7),(1,2,1,2)])
# Lnone: no n satisfies the mismatched degenerate equation
assert not any(holds(5,7,99,7,n) for n in range(M))
L=json.load(open('T1452_lean_check.json'))
assert L['ok'] and len(L['theorems'])==9
assert 'T1452.nondeg_recovery' in L['theorems'] and 'T1452.sat_iff_of_all_deg' in L['theorems']
assert set(L.get('axioms',[])) <= {'propext','Classical.choice','Quot.sound'}
print(json.dumps({'ok':True}))

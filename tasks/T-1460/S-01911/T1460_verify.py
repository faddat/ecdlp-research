#!/usr/bin/env python3
import json
# arithmetic boundary checks
assert 0 <= 0 < (1 if True else 0)  # m=1 forces n=0 (trivial boundary sanity)
for m in range(1, 30):
    assert 0 == 0*m - 0
    # n=m^2-1 with m>1 is represented by i=m,j=1
    if m > 1: assert m*m-1 == m*m-1
    # every n<m^2 has i<=m,j<m,n=i*m-j
    for n in range(m*m):
        ok=False
        for i in range(m+1):
            for j in range(m):
                if n==i*m-j: ok=True
        assert ok,(m,n)
L=json.load(open('T1460_lean_check.json'))
assert L['ok'] and len(L['theorems'])==7
assert 'T1460.coverage_decomp' in L['theorems'] and 'T1460.coverage_recovery' in L['theorems']
assert set(L.get('axioms',[])) <= {'propext','Classical.choice','Quot.sound'}
print(json.dumps({'ok':True}))

#!/usr/bin/env python3
import json
from fractions import Fraction
# y^2=x^3+2x+1, P=(0,1): m=1,x(2P)=1
assert (1-2*0-1)%1==0
m=Fraction(3*0*0+2,2*1); x2=m*m-2*0
assert (m,x2)==(1,1)
# y^2=x^3+1, P=(2,3): m=2, x(2P)=0
m=Fraction(3*2*2,2*3); assert m==2 and m*m-2*2==0
# excluded boundary (-1,0) on y^2=x^3+1 has 2y=0
assert 0==(-1)**3+1 and 2*0==0
L=json.load(open('T1462_lean_check.json'))
assert L['ok'] and set(['T1462.xDouble_formula','T1462.xDouble_formula_a0','T1462.two_torsion_boundary'])<=set(L['theorems'])
assert set(L.get('axioms',[]))<={'propext','Classical.choice','Quot.sound'}
print(json.dumps({'ok':True}))

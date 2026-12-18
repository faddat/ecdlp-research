#!/usr/bin/env python3
from fractions import Fraction as F
import json
x1,y1,x2,y2,a,b=F(0),F(1),F(8),F(23),F(2),F(1)
m=(y2-y1)/(x2-x1); c=y1-m*x1; xa=m*m-x1-x2; ya=m*xa+c
assert m==F(11,4) and xa==F(-7,16) and ya==F(-13,64)
assert ya*ya==xa**3+a*xa+b
# reflected third point has same x and lies on curve
assert (-ya)**2==xa**3+a*xa+b
L=json.load(open('T1478_lean_check.json'))
need={'T1478.chord_factorization_general','T1478.chord_factorization','T1478.xAdd_third_intersection','T1478.chord_factorization_a0','T1478.chord_sum_x_coordinate'}
assert L['ok'] and need<=set(L['theorems'])
assert set(L.get('axioms',[]))<={'propext','Classical.choice','Quot.sound'}
print(json.dumps({'ok':True}))

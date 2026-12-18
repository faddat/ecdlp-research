#!/usr/bin/env python3
"""Pure-Python recheck of the T-1447 arithmetic facts (the Lean kernel check is stored separately)."""
import json
MOD=1063
P=(1,2);Q1=(828,362);D1=(266,364);S1=(87,994);Q2=(183,362);D2=(883,699);S2=(462,44)
def oncurve(x,y): return (y*y-x*x*x-3)%MOD==0
def xadd(x1,x2,s): return (s*s-x1-x2)%MOD
def yadd(x1,y1,x3,s): return (s*(x1-x3)-y1)%MOD
def u(x): return x*x*x%MOD
assert all(oncurve(*pt) for pt in (P,Q1,D1,S1,Q2,D2,S2))
assert 1!=828 and 1!=183 and 828!=183
assert (557*(828-1))%MOD==(362-2)%MOD and xadd(1,828,557)==87 and yadd(1,2,87,557)==994
assert (488*(828-1))%MOD==(MOD-362-2)%MOD and xadd(1,828,488)==266 and yadd(1,2,266,488)==364
assert (551*(183-1))%MOD==(362-2)%MOD and xadd(1,183,551)==462 and yadd(1,2,462,551)==44
assert (1061*(183-1))%MOD==(MOD-362-2)%MOD and xadd(1,183,1061)==883 and yadd(1,2,883,1061)==699
assert (u(1),u(828),u(266))==(1,292,681)==(u(1),u(183),u(883))
assert u(87)==506 and u(462)==870 and u(87)!=u(462)
lr=json.load(open('T1447_lean_check.json'))
assert lr['ok'] and 'T1447.u_differential_addition_counterexample' in lr['theorems'] and set(lr.get('axioms',[]))<= {'propext','Classical.choice','Quot.sound'}
print(json.dumps({'ok':True}))

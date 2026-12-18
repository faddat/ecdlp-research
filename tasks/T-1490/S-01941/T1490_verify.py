#!/usr/bin/env python3
import json, math
from collections import Counter
from fractions import Fraction
D=json.load(open('T1490_results.json')); RS=[31,37,43,61,67]
def norm(a,b): return a*a-a*b+b*b
def best(r,lam,B=12):
 out={}
 for n in range(r):
  bb=None
  for a in range(-B,B+1):
   for b in range(-B,B+1):
    if (a+b*lam)%r==n:
     k=(norm(a,b),max(abs(a),abs(b)),a,b)
     if bb is None or k<bb:bb=k
  out[n]=(bb[2],bb[3])
 return out
for r in RS:
 d=D[str(r)]; lam=next(a for a in range(2,r) if (a*a+a+1)%r==0)
 assert d['lambda']==lam
 reps=best(r,lam); assert d['reps']==[[a,b] for a,b in reps.values()]
 assert all((a+b*lam)%r==n for n,(a,b) in enumerate(reps.values()))
 h=Counter((abs(a).bit_count(),abs(b).bit_count()) for a,b in reps.values())
 assert d['hist']=={f'{a},{b}':v for (a,b),v in sorted(h.items())}
 U=[sum(min(m,(T+1)*(T+2)//2+1) for m in h.values()) for T in range(5)]
 assert d['U']==U
 for n in range(r):
  key0=(norm(*reps[n]), max(abs(reps[n][0]),abs(reps[n][1])), reps[n][0], reps[n][1])
  for a in range(-6,7):
   for b in range(-6,7):
    if (a+b*lam)%r==n:
     assert key0 <= (norm(a,b),max(abs(a),abs(b)),a,b)
 assert d['max_fiber']==max(h.values()) and d['largest_fraction']==str(Fraction(max(h.values()),r))
 sat=next(T for T in range(12) if sum(min(m,(T+1)*(T+2)//2+1) for m in h.values())==r)
 assert d['saturation_T']==sat
L=json.load(open('T1490_lean_check.json'));print('lean',L['ok'],len(L['theorems']))
assert L['ok'] and len(L['theorems'])==121
need=['GLVTimingLeak.fiber31_cards','GLVTimingLeak.total31_T1_tight','GLVTimingLeak.total37_T1_tight','GLVTimingLeak.budget43_saturates','GLVTimingLeak.rep67_canonical']
assert all(n in L['theorems'] for n in need)
assert set(L.get('axioms',[]))<= {'propext','Classical.choice','Quot.sound'}
print(json.dumps({'ok':True,'rs':5,'cells':25}))

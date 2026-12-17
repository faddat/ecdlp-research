#!/usr/bin/env python3
"""Pure-stdlib verifier for T-1009 partial exact-optima package."""
import json, math
from pathlib import Path
ROOT=Path(__file__).resolve().parent
CERT=json.loads((ROOT/'t1009_all_certificates.json').read_text())
OPT=json.loads((ROOT/'t1009_optima.json').read_text())
PROOF=json.loads((ROOT/'t1009_exhaust_k1_t4_results.json').read_text())
CROSS=json.loads((ROOT/'t1009_crosscheck_results.json').read_text())

def pc(L,r):
    pats=set()
    for n in range(r):
        vals=[f[n] for f in L]
        pats.add(tuple(next((j for j in range(i) if vals[j]==vals[i]),i) for i in range(len(vals))))
    return len(pats)

def affine(c,r): return tuple((c[0]*n+c[1])%r for n in range(r))
def quad(c,r): return tuple((c[0]*n*n+c[1]*n+c[2])%r for n in range(r))
def two(e,r):
    u=e['u'];v=e['v']; h=[(u[0]*n*n+u[1]*n+u[2])*(v[0]*n*n+v[1]*n+v[2])%r for n in range(r)]
    L=[]
    for a in e['label_coeffs']:
        L.append(tuple((a[0]+a[1]*n+a[2]*n*n+a[3]*h[n])%r for n in range(r)))
    return L

# Validity of every certificate and attainability of the tabulated value.
certmap={}
for e in CERT:
    r=e['r']
    if e['kind']=='affine': L=[affine(c,r) for c in e['labels']]; used=0
    elif e['kind']=='quadratic': L=[quad(c,r) for c in e['labels']]; used=1
    elif e['kind']=='two_product': L=two(e,r); used=2
    else: raise AssertionError(e['kind'])
    assert used <= e['k']
    assert len(L)==e['t'] and all(len(f)==r for f in L)
    got=pc(L,r); assert got==e['patterns'], (e['r'],e['k'],e['t'],got,e['patterns'])
    key=(e['r'],e['k'],e['t']); assert key not in certmap; certmap[key]=e
rows=OPT['rows']; assert len(rows)==len(CERT)==50
assert len(set((x['r'],x['k'],x['t']) for x in rows))==50
bells={1:1,2:2,3:5,4:15}
tight=0
for row in rows:
    r,k,t,p=row['r'],row['k'],row['t'],row['patterns']; e=certmap[(r,k,t)]
    assert p==e['patterns']; assert row['optimum_num']==p and row['optimum_den']==r
    bound=min(r,(2**k)*(t*(t-1)//2)+1)
    assert row['degree_bound_patterns']==bound and row['degree_bound_tight']==(p==bound)
    tight+=bool(p==bound)
    if p==r:
        pass  # attaining all r secrets is unambiguously optimal
    elif k==0:
        assert p==min(r,t*(t-1)//2+1), (r,k,t,p)
    elif k==1 and t<=3:
        assert p==min(r,bells[t]), (r,k,t,p)
    elif k==1 and t==4:
        assert r in (11,13) and p==10
        assert PROOF['r11']['max_patterns_after_any_fourth']==8 and PROOF['r13']['max_patterns_after_any_fourth']==8
        assert PROOF['p3_le4_upper']==10 and PROOF['exact_t4']['r%d'%r]==10
    elif k==2 and t<=3:
        assert p==min(r,bells[t]), (r,k,t,p)
    else:
        raise AssertionError(('no proof assigned',r,k,t))
# Every (r,k) sequence is contiguous from t=1 and ends at its first success or cap.
for r in [5,7,11,13]:
 for k in [0,1,2]:
  ts=sorted(x['t'] for x in rows if x['r']==r and x['k']==k)
  assert ts==list(range(1,max(ts)+1))
  if ts[-1]==3 and r==13 and k==2:
   assert (r,k) in [(x['r'],x['k']) for x in OPT['capped_cells']]
  else:
   assert next(x for x in rows if x['r']==r and x['k']==k and x['t']==max(ts))['patterns']==r
# the single unresolved lower-bound witness (not an optimum claim)
w=OPT['unresolved_witness']; assert (w['r'],w['k'],w['t'])==(13,2,4)
WL=two({'u':w['u'],'v':w['v'],'label_coeffs':w['label_coeffs']},13); assert pc(WL,13)==11
assert w['patterns']==11
assert all(x['cap_t']==3 for x in OPT['capped_cells'] if x['k']==2 and x['r']==13)
assert CROSS['r5_k1_t3']['max']==5 and CROSS['r7_k0_t4']['max']==7
assert CROSS['r5_k1_t3']['total']==317750 and CROSS['r7_k0_t4']['total']==211876
out=dict(ok=True,certificates=50,exact_cells=50,degree_bound_tight_cells=tight,degree_bound_nontight_cells=50-tight,capped_cells=1,exhaust_k1_t4_max_with_p3eq5=8,crosscheck_r5_k1_t3_max=5,crosscheck_r7_k0_t4_max=7,unresolved_r13_k2_t4_lower=11)
print('all certificate pattern checks passed')
print('ECDLP_RESULT_JSON: '+json.dumps(out,sort_keys=True))

#!/usr/bin/env python3
"""T-1315 stdlib verifier: certifies curves, re-enumerates all degree<=D
zero-set predicate classes, redoes the exact DP, and walks every strategy tree."""
import json, hashlib
from t1315_core import CURVES, add, mul, points, rank
from t1315_small_dp import zero_sets, full_mask, compute_cell, bezout_cap_t

def isprime(n):
    if n<2:return False
    i=2
    while i*i<=n:
        if n%i==0:return False
        i+=1
    return True

def chk_tree(node,C,t,ALL,famfull,leaves):
    if 'leaf' in node:
        j=node['leaf']; assert 0<=j<len(bin(ALL))-2 and ((C>>j)&1)
        leaves.append(j); return 1
    assert node['cand']==C and node['split'] in famfull and t>0
    S=node['split']
    return (chk_tree(node['yes'],C&S,t-1,ALL,famfull,leaves)+
            chk_tree(node['no'],C&(ALL^S),t-1,ALL,famfull,leaves))

def main():
    D=json.load(open('t1315_results.json'))
    assert D['grid']=={'r':[5,7,11,13],'D':[1,2,3],'t':[0,1,2,3]}
    cert={}; nvals=0; nl=0
    for cell in D['cells']:
        r,deg=cell['r'],cell['D']; p,a,b,px,py=CURVES[r]; P=(px,py)
        if r not in cert:
            assert isprime(p) and isprime(r)
            assert (py*py-px**3-a*px-b)%p==0
            pts0=points(r,CURVES[r]); assert pts0[1]==P
            for i in range(1,r-1): assert add(pts0[i],P,p,a)==pts0[i+1]
            assert add(pts0[r-1],P,p,a) is None
            cert[r]=True
        cc=compute_cell(r,deg,3); masks=cc['families']; k=cc['dim']
        assert cell['families']==masks and cell['dim']==k and cell['num_classes']==len(masks)
        h=hashlib.sha256(','.join(map(str,sorted(full_mask(r,m) for m in masks))).encode()).hexdigest()
        assert cell['family_digest']==h
        assert cc['values']==cell['values'] and cc['trees']==cell['trees']
        gen=[min(r,t*(t-1)//2+1) for t in range(4)]
        cap=[bezout_cap_t(r,deg,t) for t in range(4)]
        assert cell['generic']==gen and cell['bezout_cap']==cap
        r301=[min(r,1+sum(min(3*deg,2**(t-i)) for i in range(1,t+1))) for t in range(4)]
        assert cell['r301_count']==r301 and cell['r301_count']==cap
        assert cell['slack_vs_r301']==[r301[t]-cell['values'][t] for t in range(4)]
        assert cell['success_fraction']==[f'{u}/{r}' for u in cell['values']]
        for t in range(4):
            leaves=[]; val=chk_tree(cell['trees'][t],(1<<r)-1,t,(1<<r)-1,set(full_mask(r,m) for m in masks),leaves)
            assert val==cell['values'][t] and len(leaves)==cell['values'][t]
            nvals+=1; nl+=len(leaves)
    print(json.dumps({'ok':True,'curves':len(cert),'cells':len(D['cells']),'values':nvals,'leaves_checked':nl},separators=(',',':')))

if __name__=='__main__': main()

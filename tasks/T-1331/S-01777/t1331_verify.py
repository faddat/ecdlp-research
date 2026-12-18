#!/usr/bin/env python3
"""Stdlib verifier for T-1331: certifies curves, re-enumerates every x-only
canonical zero-set class, redoes the exact G2 DP, checks every value, strategy
tree, exact rational, G2 bound slack and T-1315 general-predicate comparison."""
import json,hashlib
from t1331_core import CURVES, points, add, mul
from t1331_small_dp import compute_cell, full_mask, g2_bound, zero_sets_x

def isprime(n):
    if n<2:return False
    for d in range(2,int(n**.5)+1):
        if n%d==0:return False
    return True

def chk_tree(node,C,t,ALL,famfull,leaves):
    if 'leaf' in node:
        j=node['leaf'];assert 0<=j<=ALL.bit_length()-1 and ((C>>j)&1)
        leaves.append(j);return 1
    assert node['cand']==C and node['split'] in famfull and t>0
    S=node['split']
    return chk_tree(node['yes'],C&S,t-1,ALL,famfull,leaves)+chk_tree(node['no'],C&(ALL^S),t-1,ALL,famfull,leaves)

def main():
    R=json.load(open('t1331_results.json'));G={"%d_%d"% (c['r'],c['D']):c['values'] for c in json.load(open('t1331_general_ref.json'))['cells']} if False else None
    # t1331_general_ref is a flat {"r_D":[values]} mapping
    g=json.load(open('t1331_general_ref.json')); G={(int(k.split('_')[0]),int(k.split('_')[1])):v for k,v in g.items()}
    assert R['grid']=={'r':[5,7,11,13],'D':[1,2,3],'t':[0,1,2,3]}
    cert={};nval=0;nleaf=0;nclass=0
    for c in R['cells']:
        r,deg=c['r'],c['D'];p,a,b,px,py=CURVES[r];P=(px,py)
        if r not in cert:
            assert isprime(p) and isprime(r) and (py*py-px**3-a*px-b)%p==0
            pts=points(r,CURVES[r]);assert pts[1]==P
            for i in range(1,r-1):assert add(pts[i],P,p,a)==pts[i+1]
            assert add(pts[r-1],P,p,a) is None
            cert[r]=True
        cc=compute_cell(r,deg,3,G)
        assert c['families']==cc['families'] and c['dim']==cc['dim'] and c['num_classes']==cc['num_classes']
        assert c['family_digest']==cc['family_digest'] and c['values']==cc['values'] and c['trees']==cc['trees']
        assert c['g2_bound']==[g2_bound(r,deg,t) for t in range(4)]
        assert c['slack_vs_g2']==[c['g2_bound'][t]-c['values'][t] for t in range(4)]
        assert c['general_t1315']==G[(r,deg)] and c['diff_general_minus_g2']==[G[(r,deg)][t]-c['values'][t] for t in range(4)]
        assert c['success_fraction']==[f'{c["values"][t]}/{r}' for t in range(4)]
        famfull=set(full_mask(r,m) for m in c['families'])
        for t in range(4):
            leaves=[]
            v=chk_tree(c['trees'][t],(1<<r)-1,t,(1<<r)-1,famfull,leaves)
            assert v==c['values'][t] and len(leaves)==v and len(set(leaves))==len(leaves)
            nval+=1;nleaf+=len(leaves)
        nclass+=c['num_classes']
    assert nval==48 and nleaf==132 and nclass==146
    print(json.dumps({'ok':True,'curves':4,'cells':12,'values':48,'leaves_checked':132,'classes_total':nclass,
      'x_only_enumeration_recomputed':True,'trees_valid':True,'general_reference_matches':True},separators=(',',':')))
if __name__=='__main__':main()

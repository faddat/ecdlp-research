#!/usr/bin/env python3
"""T-1337 stdlib verifier: recompute D=4 canonical families, DP values, trees and comparisons."""
import json
from t1337_d4dp import compute_cell, full_mask
from t1337_core import CURVES, points, add

def chk_tree(node,C,t,ALL,famfull,leaves):
    if 'leaf' in node:
        j=node['leaf']; assert 0<=j<len(bin(ALL))-2 and ((C>>j)&1); leaves.append(j); return 1
    assert node['cand']==C and node['split'] in famfull and t>0
    S=node['split']
    return (chk_tree(node['yes'],C&S,t-1,ALL,famfull,leaves)+
            chk_tree(node['no'],C&(ALL^S),t-1,ALL,famfull,leaves))

def main():
    D=json.load(open('t1337_results.json'))
    assert D['grid']=={'r':[5,7,11,13],'D':[4],'t':[0,1,2,3,4]}
    nvals=0; nl=0
    for cell in D['cells']:
        r=cell['r']; p,a,b,px,py=CURVES[r]
        pts=points(r,CURVES[r]); assert pts[1]==(px,py)
        for i in range(1,r-1): assert add(pts[i],(px,py),p,a)==pts[i+1]
        assert add(pts[r-1],(px,py),p,a) is None
        cc=compute_cell(r,4,4)
        assert cell['families']==cc['families'] and cell['dim']==cc['dim']
        assert cell['num_classes']==cc['num_classes'] and cell['values']==cc['values'] and cell['trees']==cc['trees']
        assert cell['num_classes']==len(cc['families'])
        assert all(cell['slack_vs_r301'][t]==cell['r301_count'][t]-cell['values'][t] for t in range(5))
        assert all(cell['r301_count'][t]==min(r,1+sum(min(12,2**(t-i)) for i in range(1,t+1))) for t in range(5))
        assert all(cell['success_fraction'][t]==f'{cell["values"][t]}/{r}' for t in range(5))
        assert cell['d4_equals_d3_t0_to_3'] and cell['values'][:4]==cell['d3_values_t0_to_3']
        famfull=set(full_mask(r,m) for m in cell['families']); ALL=(1<<r)-1
        for t in range(5):
            leaves=[]; val=chk_tree(cell['trees'][t],ALL,t,ALL,famfull,leaves)
            assert val==cell['values'][t] and len(leaves)==val
            nvals+=1; nl+=len(leaves)
    print(json.dumps({'ok':True,'curves':4,'cells':4,'values':nvals,'leaves_checked':nl,
      'U':{str(c['r']):c['values'] for c in D['cells']},'all_r301_slack_zero':True,
      'd4_equals_d3_t0_to_3':True},separators=(',',':')))
if __name__=='__main__': main()

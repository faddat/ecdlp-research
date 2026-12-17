#!/usr/bin/env python3
"""Exact reachable-union DP for the r=5 and r=7 family of selector games."""
import itertools, json
from pathlib import Path
OUT=Path(__file__).resolve().parent

def masks_for(r,T):
    F=[(a,b) for a in range(r) for b in range(r)]
    inv=[0]+[pow(i,-1,r) for i in range(1,r)]
    res=set()
    for comb in itertools.combinations(F,T):
        m=0
        for i in range(T):
            a,b=comb[i]
            for j in range(i):
                c,d=comb[j]
                if a!=c: m|=1<<((d-b)*inv[(a-c)%r]%r)
        res.add(m)
    return res

def options(r,masks):
    full=(1<<r)-1; opts=set()
    for m in masks:
        rest=full^m
        if rest==0: opts.add(full)
        else:
            while rest:
                b=rest&-rest; rest-=b; opts.add(m|b)
    return opts

def max_union(r,opts,m):
    full=(1<<r)-1; reach={0}
    for _ in range(m):
        reach={a|b for a in reach for b in opts}
        if full in reach: return r,reach
    return max(x.bit_count() for x in reach),reach

def main():
    rows=[]
    for r in (5,7):
        for T in (1,2,3,4):
            masks=masks_for(r,T); opts=options(r,masks); B=min(r,T*(T-1)//2+1)
            for S in (0,1,2,3):
                M,reach=max_union(r,opts,1<<S)
                assert M==min(r,(1<<S)*B), (r,T,S,M)
                rows.append({'r':r,'T':T,'S':S,'dp_max':M,'formula':min(r,(1<<S)*B),
                             'num_options':len(opts),'reachable_union_masks':len(reach)})
            print('r,T',r,T,'options',len(opts),'all DPs match',flush=True)
    (OUT/'union_dp_results.json').write_text(json.dumps({'rows':rows},indent=1))
    print(json.dumps({'ok':True,'cells':len(rows)}))
if __name__=='__main__': main()

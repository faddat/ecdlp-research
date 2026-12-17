#!/usr/bin/env python3
"""Explicit finite witness for T-1148: r=11, T=3, memory parameter M=2 bound 8.
The complete exhaustive optimum over comparison-only Strat for memory 4 is 9 > 8.
This script reconstructs one attaining decision tree and recomputes its exact solved count.
Pure stdlib; <1s. A 'family' is one such Strat (K=1) or any number of copies."""
import json, math, sys, hashlib
from functools import lru_cache
r, M, T = 11, 4, 3
def ev(f,n): return (f[0]+f[1]*n)%r
@lru_cache(None)
def val(held,S,t):
    if not S: return 0
    b = 1
    if t == 0: return b
    for i in range(len(held)):
        for j in range(len(held)):
            for sg in (1,-1):
                f=((held[i][0]+sg*held[j][0])%r,(held[i][1]+sg*held[j][1])%r)
                parts={}
                for n in S:
                    v=ev(f,n); o=None
                    for idx,h in enumerate(held):
                        if ev(h,n)==v: o=idx; break
                    parts.setdefault(o,[]).append(n)
                if len(parts)==1 and None in parts: continue
                for st in [None]+list(range(len(held))):
                    if st is None: nh=held
                    elif len(held)<M: nh=held+(f,)
                    else: nh=held[:st]+(f,)+held[st+1:]
                    tot=sum(val(nh,frozenset(p),t-1) for p in parts.values())
                    if tot>b: b=tot
    return b
held0=((1,0),(0,1)); S0=frozenset(n for n in range(r) if n!=1)
opt=1+val(held0,S0,T)
print('optimum with memory',M,':',opt)
# reconstruct one attaining strategy
def rec(held,S,t):
    if not S: return {'guess':0}
    if t==0: return {'guess':min(S)}
    target=val(held,S,t)
    for i in range(len(held)):
        for j in range(len(held)):
            for sg in (1,-1):
                f=((held[i][0]+sg*held[j][0])%r,(held[i][1]+sg*held[j][1])%r)
                parts={}
                for n in S:
                    v=ev(f,n); o=None
                    for idx,h in enumerate(held):
                        if ev(h,n)==v: o=idx; break
                    parts.setdefault(o,[]).append(n)
                if len(parts)==1 and None in parts: continue
                for st in [None]+list(range(len(held))):
                    if st is None: nh=held
                    elif len(held)<M: nh=held+(f,)
                    else: nh=held[:st]+(f,)+held[st+1:]
                    tot=sum(val(nh,frozenset(p),t-1) for p in parts.values())
                    if tot==target:
                        return {'query':[i,j,sg],'store':st,'children':{('none' if o is None else str(o)):rec(nh,frozenset(p),t-1) for o,p in parts.items()}}
    raise AssertionError('no attaining choice')
tree=rec(held0,S0,T)
# Evaluate the reconstructed Strat directly (without using val) from the root.
def solved_n(n):
    held=held0; t=T; tr=tree
    while 'query' in tr:
        i,j,sg=tr['query']; f=((held[i][0]+sg*held[j][0])%r,(held[i][1]+sg*held[j][1])%r)
        o=None
        for idx,h in enumerate(held):
            if ev(h,n)==ev(f,n): o=idx; break
        st=tr['store']
        if st is None: pass
        elif len(held)<M: held=held+(f,)
        else: held=held[:st]+(f,)+held[st+1:]
        tr=tr['children']['none' if o is None else str(o)]
    return tr['guess']==n
solved=1+sum(solved_n(n) for n in range(r) if n!=1)
bound2=2+sum(min(2+k,2) for k in range(T))
print('reconstructed solved',solved,'bound_M2',bound2,'average over K=1',solved,'exceeds',solved>bound2)
print('top struct', {k:tree[k] for k in ('query','store')}, 'children', list(tree['children'])) 
open('t1148_witness_tree.json','w').write(json.dumps(tree))
print(json.dumps({'r':r,'family_M':4,'bound_M':2,'T':T,'K':1,'solved':solved,'bound_M2':bound2,'exceeds':solved>bound2,'solved_set':[n for n in range(r) if n==1 or solved_n(n)],'tree_sha256':hashlib.sha256(json.dumps(tree,sort_keys=True).encode()).hexdigest()}))

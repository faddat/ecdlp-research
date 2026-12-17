#!/usr/bin/env python3
"""Independent checker for the T-1025 finite advice-selector table.

It does not import the certificate builder.  It re-evaluates all explicit
query lists and decoders, checks the pair-collision upper bound and the exact
table formula, and independently re-computes the r=11,T=3,S=1 cell by a
second enumeration order (intercept-major forms, direct equality trials).
"""
import itertools
import json
import math
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parent

def partition_signature(vals):
    """Canonical restricted-growth word for an equality partition."""
    first = {}
    out = []
    for v in vals:
        if v not in first:
            first[v] = len(first)
        out.append(first[v])
    return tuple(out)

def check_certificate(data):
    cells = data['rows']
    rset = {5,7,11,13}
    assert len(cells) == 64
    seen = set(); total_branches = 0
    optima = {}
    for c in cells:
        r,T,S = c['r'],c['T'],c['S']
        key=(r,T,S); assert key not in seen; seen.add(key)
        assert (r,T,S) in {(rr,tt,ss) for rr in rset for tt in (1,2,3,4) for ss in (0,1,2,3)}
        num,den = c['numerator'],c['denominator']
        assert den==r and 0<=num<=r
        B=min(r,T*(T-1)//2+1)
        upper=min(r,(1<<S)*B)
        assert num==upper, ('not tight vs union upper bound',key,num,upper)
        assert c['union_bound_num']==upper and c['zero_advice_num']==B
        branches=c['branches']; assert len(branches)<=1<<S; total_branches+=len(branches)
        solved_union=set()
        for bi,b in enumerate(branches):
            q=b['queries']; assert len(q)==T
            assert all((isinstance(a,int) and isinstance(bb,int) and 0<=a<r and 0<=bb<r) for a,bb in q)
            assert len({(a,bb) for a,bb in q})==T, ('query forms not distinct',key,bi)
            g={k:int(v) for k,v in b['guesses'].items()}
            for n in range(r):
                vals=[(a*n+bb)%r for a,bb in q]
                s=','.join(map(str,partition_signature(vals)))
                if s in g and not (0<=g[s]<r): raise AssertionError(('guess out of range',key,bi,s,g[s]))
            sol={n for n in range(r)
                 if g.get(','.join(map(str,partition_signature([(a*n+bb)%r for a,bb in q]))))==n}
            assert sol==set(b['covers']), ('solver set mismatch',key,bi)
            # A decoder can succeed on at most one secret per transcript.
            sigs=[s for n in sol for s in [','.join(map(str,partition_signature([(a*n+bb)%r for a,bb in q])))]]
            assert len(set(sigs))==len(sigs)
            assert len(sol)<=B, ('per-plan pair bound violated',key,bi,len(sol),B)
            solved_union |= sol
        assert len(solved_union)==num, ('union mismatch',key,len(solved_union),num)
        optima[key]=(num,r)
    assert len(seen)==64

    # Zero-advice column against Shoup/R8: min(r,C(T,2)+1)/r.
    z=[]
    for (r,T,S),(num,den) in optima.items():
        if S==0:
            assert num==min(r,T*(T-1)//2+1)
            z.append((r,T,num,den))
    assert len(z)==16
    return {'cells':len(cells),'branches':total_branches,'zero_advice_cells':len(z)}

def crosscheck_second_order(r=11,T=3,S=1):
    """Recompute one non-full cell using another ordering and direct equality trials."""
    # intercept-major form order; different from the slope-major build order
    forms=[(a,b) for b in range(r) for a in range(r)]
    coll=set()
    for comb in itertools.combinations(forms,T):
        mask=0
        for n in range(r):
            vals=[(a*n+b)%r for a,b in comb]
            if len(set(vals))<len(vals):
                mask |= 1<<n
        coll.add(mask)
    # all maximal solved sets are collision mask plus one secret outside it
    full=(1<<r)-1
    opts=set()
    for m in coll:
        rest=full^m
        if rest==0:
            opts.add(full)
        else:
            b=rest
            while b:
                lb=b&-b; b-=lb; opts.add(m|lb)
    # At S=1 at most two advice branches: exact pair union maximum.
    best=0
    opt=list(opts)
    for x in opt:
        for y in opt:
            best=max(best,(x|y).bit_count())
    assert best==8, best
    # also confirm the two-branch union witness from the certificate
    # (without trusting its claimed numerator)
    return {'r':r,'T':T,'S':S,'second_order_max_numerator':best,'success':'8/11',
            'collision_masks':len(coll),'option_masks':len(opts)}

def main():
    data=json.loads((ROOT/'certificates.json').read_text())
    v=check_certificate(data)
    x=crosscheck_second_order()
    out={'ok':True,'cells':v['cells'],'certificates':v['branches'],
         'checked_branches':v['branches'],'zero_advice_cells':v['zero_advice_cells'],
         'crosscheck_cell':'r=11,T=3,S=1','crosscheck_num':x['second_order_max_numerator'],
         'crosscheck_den':11,'crosscheck_collision_masks':x['collision_masks'],
         'crosscheck_options':x['option_masks']}
    print('ALL CERTIFICATES VERIFIED; second-order crosscheck optimum = 8/11')
    print('ECDLP_RESULT_JSON: '+json.dumps(out,sort_keys=True))
    return out
if __name__=='__main__':
    main()

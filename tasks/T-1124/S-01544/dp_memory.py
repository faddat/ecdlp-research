#!/usr/bin/env python3
"""Exact memory-limited equality-oracle game DP (T-1124 prototype).

Game: secret n uniform in Z_r. At each of up to T queries the strategy chooses
an affine form q(n)=a+b*n.  It keeps at most M previously queried labels in
memory; the oracle answer says which of those retained labels equal q(n)
(a subset of slots) or none.  After seeing the answer the strategy may keep
any subset (<=M) of old slots plus the new label.  At a leaf it guesses n.
Objective: maximum number of n solved (= r * max success probability).
"""
from functools import lru_cache
import sys

def solve(r, T, M, verbose=False):
    forms=[(a,b) for a in range(r) for b in range(r)]
    vals={}
    for f in forms:
        a,b=f
        vals[f]=tuple((a+b*n)%r for n in range(r))

    def canon(C, mem):
        # remove duplicate values on C; sort; memory holds forms as (a,b)
        seen=set(); out=[]
        for f in mem:
            sig=tuple(vals[f][n] for n in C)
            if sig not in seen:
                seen.add(sig); out.append(f)
        out.sort()
        return tuple(out)

    from itertools import combinations
    def subsets_up_to(memq, k):
        # all subsets size<=k (unique tuples); memq small
        s=set()
        n=len(memq)
        for i in range(0,min(k,n)+1):
            for comb in combinations(memq,i): s.add(tuple(sorted(comb)))
        return s

    @lru_cache(maxsize=None)
    def V(C, mem, t):
        # C is a bitmask over n in range(r); mem sorted tuple after canon
        if C==0: return 0
        if t==0: return 1
        # list of n in C
        ns=[n for n in range(r) if C>>n & 1]
        best=0
        for q in forms:
            # group n by response signature: which memory slot indices are equal
            branches={}
            qv=vals[q]
            for n in ns:
                sig=0
                for i,f in enumerate(mem):
                    if vals[f][n]==qv[n]: sig|=1<<i
                branches.setdefault(sig,0)
                branches[sig]|=1<<n
            total=0
            avail=list(mem)+[q]
            for Cb in branches.values():
                # choose memory subset after this branch (from avail)
                bm=max(V(Cb, canon([n for n in range(r) if Cb>>n&1], s), t-1)
                       for s in subsets_up_to(avail,M))
                total+=bm
            if total>best: best=total
        return best

    full=(1<<r)-1
    v=V(full,(),T)
    return v, V.cache_info()

if __name__=='__main__':
    for r in (5,7):
        for T in range(0,4):
            for M in range(1,4):
                v,info=solve(r,T,M)
                print(f"r={r} T={T} M={M}: solved={v} prob={v}/{r} cache={info}",flush=True)

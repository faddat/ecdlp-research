#!/usr/bin/env python3
"""Second, independently coded DP for the memory-limited equality-oracle game (T-1124).

State representation differs from dp_memory.py: memory labels are stored as their
value vectors on the current consistent-secret set (not as affine-form pairs), and
the consistent set is a tuple of ints rather than a bit mask.
"""
from functools import lru_cache
from itertools import combinations

def solve_alt(r, T, M):
    aff = []
    for a in range(r):
        for b in range(r):
            aff.append(tuple((a+b*n) % r for n in range(r)))
    aff = sorted(set(aff))                 # distinct affine functions on Z_r
    full = tuple(range(r))

    def restrict(vec, C):
        return tuple(vec[n] for n in C)

    def canon(C, vecs):
        # unique restrictions, sorted; at most M kept by caller
        return tuple(sorted(set(restrict(v,C) for v in vecs)))

    from functools import lru_cache
    @lru_cache(maxsize=None)
    def V(C, mem, t):
        # C tuple of secrets; mem tuple of value vectors parallel to C (len(C))
        if not C: return 0
        if t == 0: return 1
        best = 0
        for q in aff:
            qC = restrict(q, C)
            groups = {}
            for i in range(len(C)):
                # signature: which memory labels agree with q at C[i]
                sig = tuple(1 if mem[j][i] == qC[i] else 0 for j in range(len(mem)))
                groups.setdefault(sig, [])
                groups[sig].append(i)
            total = 0
            for xs in groups.values():
                Cb = tuple(C[i] for i in xs)
                # available labels: old memory + q, restricted to Cb
                avail = []
                for v in mem:
                    avail.append(tuple(v[i] for i in xs))
                avail.append(tuple(qC[i] for i in xs))
                # dedupe
                avail = list(dict.fromkeys(avail))
                bestb = 0
                for k in range(0, min(M, len(avail)) + 1):
                    for sub in combinations(range(len(avail)), k):
                        nm = tuple(sorted(avail[j] for j in sub))
                        val = V(Cb, nm, t-1)
                        if val > bestb: bestb = val
                total += bestb
            if total > best: best = total
        return best

    return V(full, (), T)

if __name__ == '__main__':
    import time, sys
    cells=[]
    for r in (5,7):
        for T in range(0,4):
            for M in (1,2,3):
                cells.append((r,T,M))
    for r,T,M in cells:
        t0=time.time(); v=solve_alt(r,T,M)
        print(r,T,M,'->',v,'alt-time',round(time.time()-t0,2),flush=True)

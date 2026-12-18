#!/usr/bin/env python3
"""T-1246 exact block-I/O DP for comparison-only generic ECDLP (small r).

Model (stated in REPORT_T1246.md):
 - M slots hold forms (a,b)=aP+bQ; initial slots 0,1 are P=(1,0), Q=(0,1).
   The observation n=1 (P=Q) is free, as in the R21.1/MemGGM model.
 - slots are grouped in consecutive B-slot blocks: block(i)=i//B.
 - A query chooses two occupied slots i,j and sign s in {+,-}; f=h_i + s*h_j,
   pays one group operation, and pays one block read for every distinct block
   among {block(i),block(j)} (one if same block).  The equality oracle returns
   the first slot index whose form has the same value as f, or None.
 - The algorithm then either discards f (no write I/O) or stores it (one block
   write I/O): into a new slot if len(held)<M, or by overwriting any existing slot.
 - I = counted block reads+writes; T = number of group queries.
 - The objective is the maximum number of the r secrets solved (uniform prior),
   equivalently success probability = count/r.
"""
import functools, json, time

def solve_counts(r, M=4, B=2, Tmax=3, Imax=12):
    def ev(f,n): return (f[0]+f[1]*n) % r
    @functools.lru_cache(None)
    def val(held, S, t, ib):
        # held: tuple of (a,b) forms, no empty slots; length <= M
        if not S: return 0
        best = 1
        if t <= 0 or ib <= 0: return best
        L = len(held)
        acts = {}
        for i in range(L):
            for j in range(i, L):
                for sg in (1, -1):
                    f = ((held[i][0]+sg*held[j][0]) % r,
                         (held[i][1]+sg*held[j][1]) % r)
                    c = len({i//B, j//B})
                    if c > ib: continue
                    if f not in acts or c < acts[f]:
                        acts[f] = c
        for f, c in acts.items():
                    parts = {}
                    for n in S:
                        v = ev(f, n); o = None
                        for idx, h in enumerate(held):
                            if ev(h, n) == v:
                                o = idx; break
                        parts.setdefault(o, []).append(n)
                    # store options
                    if L < M:
                        newholds = [None, held + (f,)]
                    else:
                        newholds = [None] + [held[:st] + (f,) + held[st+1:] for st in range(L)]
                    for nh in newholds:
                        wcost = 0 if nh is None else 1
                        if c + wcost > ib: continue
                        tot = 0
                        for p in parts.values():
                            tot += val(held if nh is None else nh,
                                       frozenset(p), t-1, ib-c-wcost)
                        if tot > best:
                            best = tot
                            if best == len(S):
                                return best
        return best
    held0 = ((1,0),(0,1))
    S0 = frozenset(n for n in range(r) if n != 1)
    rows = {}
    for T in range(1, Tmax+1):
        best_by_I = {}
        prev = 0
        for I in range(0, Imax+1):
            cnt = 1 + val(held0, S0, T, I)
            best_by_I[I] = cnt
        rows[T] = best_by_I
    return rows

if __name__ == '__main__':
    t0=time.time()
    for M in [4]:
      for B in [1,2,4]:
        rows=solve_counts(5,M,B,3,12)
        print('r5 M',M,'B',B, {T:max(v.values()) for T,v in rows.items()}, 'sec',round(time.time()-t0,2),flush=True)
        for T,v in rows.items(): print(' ',T,v)

#!/usr/bin/env python3
"""Brute-force check of the memory-bounded bound (T-1123), pure stdlib.
Exhaustive optimum over all deterministic adaptive strategies (in-range slots, sign, store/evict
choice, answers = first held label equal to the new label) in the model of MemGGM.lean, started from
held = [P, Q] with the free initial observation n = 1.  Compare with the proved bound
2 + sum_{k<T} min(2+k, M) and the Shoup bound C(T+2,2)+1."""
import json, math, time
from functools import lru_cache
t0 = time.time()
def best(r, M, T):
    def ev(f, n): return (f[0] + f[1]*n) % r
    @lru_cache(None)
    def val(held, S, t):
        if not S: return 0
        b = 1                                    # guess one secret (done)
        if t == 0: return b
        for i in range(len(held)):
            for j in range(len(held)):
                for sg in (1, -1):
                    f = ((held[i][0] + sg*held[j][0]) % r, (held[i][1] + sg*held[j][1]) % r)
                    parts = {}
                    for n in S:
                        v = ev(f, n); o = None
                        for idx, h in enumerate(held):
                            if ev(h, n) == v: o = idx; break
                        parts.setdefault(o, []).append(n)
                    if len(parts) == 1 and None in parts:
                        pass
                    stores = [None] + list(range(len(held)))
                    for st in stores:
                        if st is None: nh = held
                        elif len(held) < M: nh = held + (f,)
                        else: nh = held[:st] + (f,) + held[st+1:]
                        tot = sum(val(nh, frozenset(p), t-1) for p in parts.values())
                        if tot > b: b = tot
        return b
    held0 = ((1, 0), (0, 1))
    S = frozenset(n for n in range(r) if n != 1)
    return 1 + val(held0, S, T)
rows = []; ok = True
for r in (5, 7, 11, 13):
    for M in (2, 3, 4):
        for T in (1, 2, 3, 4):
            if T == 4 and r > 7: continue
            v = best(r, M, T)
            bound = 2 + sum(min(2+k, M) for k in range(T))
            shoup = math.comb(T+2, 2) + 1
            ok &= v <= min(bound, r) and bound <= shoup + (0 if M >= T+2 else 10**9) and (M < T+2 or bound == shoup)
            rows.append([r, M, T, v, bound, shoup])
print(json.dumps({"ok": bool(ok), "cells": len(rows), "rows": rows, "tight_cells": sum(1 for x in rows if x[3] == min(x[4], x[0])), "secs": round(time.time()-t0, 1)}))

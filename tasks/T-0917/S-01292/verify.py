import json, math, time
t0 = time.time()
res = json.load(open("results.json"))
def exhaustive(r, t):
    FA = [0] * 8; FB = [0] * 8
    def solve(S, d):
        if d == t: return 1 if S else 0
        best = 0
        for a in range(r):
            for b in range(r):
                if d == 0 and not (a == 0 and b in (0, 1)): continue   # value-space affine symmetry
                FA[d], FB[d] = a, b
                grp = {}
                for n in S:
                    v = (a + b * n) % r; key = 0
                    for j in range(d):
                        if (FA[j] + FB[j] * n) % r == v: key |= 1 << j
                    grp.setdefault(key, []).append(n)
                tot = 0
                for g in grp.values():
                    tot += solve(g, d + 1); FA[d], FB[d] = a, b
                best = max(best, tot)
        return best
    return solve(list(range(r)), 0)
checked = 0
for key, v in res.items():
    r, t = map(int, key.split(","))
    bound = min(r, math.comb(t, 2) + 1)
    assert v["max_solved"] <= math.comb(t, 2) + 1 and v["max_solved"] == bound, key   # bound is attained
    if r ** (2 * (t - 1)) * r <= 1400 or (r <= 13 and t <= 3) or (r <= 5 and t <= 4):
        assert exhaustive(r, t) == v["max_solved"], key; checked += 1
assert time.time() - t0 < 110
print(json.dumps({"ok": True, "cells": len(res), "cells_reexhausted_in_python": checked, "bound_attained_everywhere": True}))

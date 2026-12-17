import itertools, json, math, sys

def pinned_count(elems, r):
    """number of distinct secrets n pinned by some pair of elements (a,b),(a',b') with b != b':  a+bn = a'+b'n"""
    pins = set()
    el = list(elems)
    for i in range(len(el)):
        a, b = el[i]
        for j in range(i + 1, len(el)):
            a2, b2 = el[j]
            if b != b2:
                pins.add(((a2 - a) * pow(b - b2, -1, r)) % r)
    return len(pins)

def expand(state, r):
    el = sorted(state); out = set()
    for x in el:
        for y in el:
            s = ((x[0] + y[0]) % r, (x[1] + y[1]) % r)
            if s not in state: out.add(frozenset(state | {s}))
            d = ((x[0] - y[0]) % r, (x[1] - y[1]) % r)
            if d != (0, 0) or True:
                if d not in state: out.add(frozenset(state | {d}))
    return out

def search(r, tmax):
    start = frozenset({(1, 0), (0, 1)})   # P = 1 + 0 n, Q = 0 + 1 n
    layer = {start}; res = []
    for t in range(0, tmax + 1):
        best = max(pinned_count(s, r) for s in layer)
        succ = min(r, best + 1)
        res.append({"t": t, "states": len(layer), "max_pinned": best, "opt_num": succ, "opt": f"{succ}/{r}", "generic_bound": min(r, math.comb(t + 2, 2) + 1)})
        if succ == r: break
        nxt = set()
        for s in layer: nxt |= expand(s, r)
        layer = nxt
    return res


def pattern_count(elems, r):
    """independent method: simulate equality answers of every pair for every secret n and count distinct patterns
    (non-adaptive optimum = number of distinct patterns, one guess per pattern)."""
    el = sorted(elems); pats = set()
    for n in range(r):
        vals = [(a + b * n) % r for a, b in el]
        pats.add(tuple(vals[i] == vals[j] for i in range(len(vals)) for j in range(i + 1, len(vals))))
    return len(pats)

if __name__ == "__main__":
    EXP = {5: ["2/5", "4/5", "5/5"], 7: ["2/7", "4/7", "6/7", "7/7"], 11: ["2/11", "4/11", "6/11", "9/11", "11/11"], 13: ["2/13", "4/13", "6/13", "9/13", "12/13", "13/13"]}
    ok = True; gaps = 0; cells = 0
    for r, exp in EXP.items():
        res = search(r, 6)
        ok &= [x["opt"] for x in res] == exp
        # method 2 on every state of every layer
        layer = {frozenset({(1, 0), (0, 1)})}
        for t in range(len(res)):
            m1 = max(min(r, pinned_count(s, r) + 1) for s in layer)
            m2 = max(pattern_count(s, r) for s in layer)
            ok &= (m1 == m2 == res[t]["opt_num"]); cells += 1
            ok &= res[t]["opt_num"] <= res[t]["generic_bound"]
            gaps += res[t]["opt_num"] < res[t]["generic_bound"]
            nxt = set()
            for s in layer: nxt |= expand(s, r)
            layer = nxt
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok), "cells": cells, "cells_strictly_below_generic_bound": gaps, "r13_t4": "12/13", "first_full_t": {"5": 2, "7": 3, "11": 4, "13": 5}}))

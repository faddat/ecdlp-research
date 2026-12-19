#!/usr/bin/env python3
"""Exhaustive small-case cross-check of the bound |win set| <= C(t,2)+1 for the weight-w game (r <= 200),
plus a static audit of Main.lean (theorem names, no sorry/axiom/#eval)."""
import itertools, json, re
from math import comb

def weight_set(r, b, w):
    return sorted({sum(1 << i for i in S) % r for S in itertools.combinations(range(b), w)})

def pair_mask(f, g, r, idx):
    (a1, b1), (a2, b2) = f, g
    if f == g or b1 == b2: return 0
    n = (a2 - a1) * pow(b1 - b2, -1, r) % r   # unique collision point
    return 1 << idx[n] if n in idx else 0

def max_win(r, W, t):
    idx = {n: i for i, n in enumerate(W)}
    forms = [(a, b) for a in range(r) for b in range(r)]
    # fix first form (0,0) WLOG? no: keep full search over all t-subsets, but use translation symmetry n -> a-shift is not
    # symmetric on W, so the search is exhaustive over all unordered t-subsets of forms.
    pm = {}
    for i, f in enumerate(forms):
        for j in range(i + 1, len(forms)):
            pm[(i, j)] = pair_mask(f, forms[j], r, idx)
    full = (1 << len(W)) - 1
    best = 0
    for comb_ in itertools.combinations(range(len(forms)), t):
        m = 0
        for x in range(t):
            for y in range(x + 1, t):
                m |= pm[(comb_[x], comb_[y])]
        win = bin(m).count("1") + (1 if m != full else 0)   # the guess takes one uncovered secret
        if win > best: best = win
    return best

def main():
    rows = []
    cases = [(11, 3, 1), (11, 3, 2), (13, 3, 1), (13, 3, 2), (17, 4, 1), (17, 4, 2), (17, 4, 3)]
    for r, b, w in cases:
        assert 2 ** b <= r
        W = weight_set(r, b, w); assert len(W) == comb(b, w)
        for t in (2, 3):
            if r == 17 and t == 3 and w != 2: continue
            m = max_win(r, W, t); bound = min(comb(t, 2) + 1, len(W))
            rows.append({"r": r, "b": b, "w": w, "N": len(W), "t": t, "max_win": m, "bound": comb(t, 2) + 1, "tight": m == bound, "ok": m <= comb(t, 2) + 1})
            print(rows[-1])
    # uniform case W = all of Z_r
    for r in (11, 13):
        W = list(range(r))
        for t in (2, 3):
            m = max_win(r, W, t)
            rows.append({"r": r, "b": 0, "w": -1, "N": r, "t": t, "max_win": m, "bound": comb(t, 2) + 1, "tight": m == comb(t, 2) + 1, "ok": m <= comb(t, 2) + 1})
            print(rows[-1])
    src = open("Main.lean").read()
    names = re.findall(r"^theorem\s+(\S+)", src, re.M)
    audit = {"theorems": len(names), "sorry": bool(re.search(r"\bsorry\b", src)), "axioms": len(re.findall(r"^axiom\b", src, re.M)), "eval": "#eval" in src}
    print(audit)
    print(json.dumps({"cases": len(rows), "all_within_bound": all(x["ok"] for x in rows), "tight_cases": sum(x["tight"] for x in rows),
                      "theorems": audit["theorems"], "sorry": audit["sorry"]}))
main()

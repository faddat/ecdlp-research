"""Exact optima for algebraic-group-model (linear representation, equality-only) discrete-log programs.
Model: secret n uniform in Z_r.  Held elements e_k carry forms (a_k,b_k) with value a_k + b_k n; e_0=P=(1,0), e_1=Q=(0,1).
Each of t operations creates one new element; the oracle answers which earlier element (smallest index) it equals, or 'new'.
  Model I  : the new element is c*e_i + d*e_j for ANY coefficients (so its form is any vector of Z_r^2).
  Model II : the new element is s1*e_i + s2*e_j, s in {+1,-1}, i<=j (group addition / subtraction / doubling).
Success = final guess equals n.  Value = number of n solved by the best deterministic adaptive algorithm (randomised = mixture).
Three independent computations:
  (A) pinned-set optimum  1 + max |union of pair collision values|  (Lemma: adaptivity does not help), Models I and II;
  (B) exact adaptive game value by dynamic programming over (candidate set, forms, remaining ops) -- no lemma used;
  (C) the generic counting bound min(r, C(t+2,2)+1).
"""
import json, time, sys
from math import comb
from functools import lru_cache
T0 = time.time()

def coll(g, h, r):
    (a, b), (a2, b2) = g, h
    return None if b == b2 else (a2 - a) * pow(b - b2, -1, r) % r

def pinned(forms, r):
    S = set(); L = list(forms)
    for i in range(len(L)):
        for j in range(i + 1, len(L)):
            c = coll(L[i], L[j], r)
            if c is not None: S.add(c)
    return S

def model1_opt(r, t):
    vecs = [(a, b) for a in range(r) for b in range(r)]
    best = 0
    def rec(els, pin, start, left):
        nonlocal best
        best = max(best, len(pin))
        if left == 0 or best == r: return
        if len(pin) + left * len(els) + left * (left - 1) // 2 <= best: return
        for idx in range(start, len(vecs)):
            v = vecs[idx]
            if v in els: continue
            new = set(pin)
            for g in els:
                c = coll(g, v, r)
                if c is not None: new.add(c)
            rec(els + [v], new, idx + 1, left - 1)
            if best == r: return
    rec([(1, 0), (0, 1)], {1 % r}, 0, t)   # P vs Q collide at n = 1
    return min(r, best + 1)

def model2_levels(r, tmax):
    level = {((1, 0), (0, 1))}; out = []
    for t in range(tmax + 1):
        best = max(len(pinned(f, r)) for f in level)
        out.append(min(r, best + 1))
        if out[-1] == r: break
        nxt = set()
        for f in level:
            L = list(f)
            for i in range(len(L)):
                for j in range(i, len(L)):
                    for s1 in (1, -1):
                        for s2 in (1, -1):
                            v = ((s1 * L[i][0] + s2 * L[j][0]) % r, (s1 * L[i][1] + s2 * L[j][1]) % r)
                            if v != (0, 0) and v not in f: nxt.add(tuple(sorted(f + (v,))))
        level = nxt
    return out

def game_value(r, t, model):
    """exact adaptive value: number of secrets solved by the best deterministic adaptive algorithm"""
    @lru_cache(maxsize=None)
    def V(C, forms, left):
        if left == 0: return 1
        L = list(forms)
        if model == 1: cands = [(a, b) for a in range(r) for b in range(r)]
        else: cands = sorted({((s1 * L[i][0] + s2 * L[j][0]) % r, (s1 * L[i][1] + s2 * L[j][1]) % r)
                              for i in range(len(L)) for j in range(i, len(L)) for s1 in (1, -1) for s2 in (1, -1)})
        best = 1
        for v in cands:
            if v == (0, 0) or v in L: continue
            classes = {}
            for n in C:
                val = (v[0] + v[1] * n) % r
                key = next((k for k, g in enumerate(L) if (g[0] + g[1] * n) % r == val), -1)
                classes.setdefault(key, []).append(n)
            tot = sum(V(frozenset(c), forms + (v,), left - 1) for c in classes.values())
            best = max(best, tot)
        return best
    init = [c for c in (frozenset([1 % r]), frozenset(range(r)) - {1 % r}) if c]   # oracle first answers whether P == Q (n = 1)
    return sum(V(c, ((1, 0), (0, 1)), t) for c in init)

def main():
    rows = []; ok = True
    for r in (5, 7, 11, 13):
        m2 = model2_levels(r, 6)
        t = 0
        while True:
            G = min(r, comb(t + 2, 2) + 1)
            o1 = model1_opt(r, t)
            o2 = m2[t] if t < len(m2) else r
            ok &= (o1 == G) and (o2 <= G)
            rows.append(dict(r=r, t=t, generic=G, model1=o1, model2=o2))
            if G == r and o2 == r: break
            t += 1
    cross = []
    for (r, tmax, model) in ((5, 2, 1), (5, 3, 2), (7, 2, 1), (7, 3, 2), (11, 4, 2), (13, 4, 2), (11, 2, 1), (13, 2, 1)):
        for t in range(tmax + 1):
            g = game_value(r, t, model)
            ref = next(x for x in rows if x["r"] == r and x["t"] == t)["model%d" % model] if any(x["r"] == r and x["t"] == t for x in rows) else r
            cross.append((r, t, model, g, ref)); ok &= (g == ref)
    print(json.dumps({"ok": bool(ok), "table": rows, "dp_crosscheck": cross, "seconds": round(time.time() - T0, 1)}, sort_keys=True))
if __name__ == "__main__":
    main()

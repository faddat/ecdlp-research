import os, sys, json, math, itertools, time
t0 = time.time()
try: _d = os.path.dirname(os.path.abspath(__file__))
except NameError: _d = os.getcwd()
src = open(os.path.join(_d, "Main.lean")).read()
# 1. static lint of the Lean file: no unfinished proofs, no axioms/macros/commands
import re
body = re.sub(r"/-.*?-/", "", src, flags=re.S)
for bad in ("sorry", "native_decide", "axiom", "#eval", "#check", "#print", "macro", "admit", "unsafe", "implemented_by"):
    assert bad not in body, bad
assert src.count("theorem ") >= 20 and "solvedOn_card_le" in src and "inst_weight_17" in src
# 2. embedding cardinalities: |interval(w)| = w and |weightSet(m,h)| = C(m,h) in Z/r for every prime r and 2^m <= r
def primes(n): return [q for q in range(2, n) if all(q % d for d in range(2, int(q ** .5) + 1))]
checked = 0
for r in primes(70):
    for w in range(0, r + 1): assert len({k % r for k in range(w)}) == w; checked += 1
    for m in range(0, 7):
        if 2 ** m > r: continue
        for h in range(0, m + 1):
            S = {sum(1 << i for i in s) % r for s in itertools.combinations(range(m), h)}; assert len(S) == math.comb(m, h); checked += 1
# 3. exhaustive optimum over ALL adaptive deterministic strategies restricted to a secret set Sigma in Z/r (fresh code):
#    node = (set of consistent secrets, earlier forms); a form (a,b) splits the set by the pattern of coincidences with the earlier forms; every group is optimised separately.
def best(r, Sigma, t):
    forms = [(a, b) for a in range(r) for b in range(r)]
    def rec(S, hist, left):
        if not S: return 0
        if left == 0: return 1
        bestv = 0
        for f in forms:
            groups = {}
            for n in S: groups.setdefault(tuple((g[0] + g[1] * n) % r == (f[0] + f[1] * n) % r for g in hist), []).append(n)
            v = sum(rec(tuple(G), hist + (f,), left - 1) for G in groups.values())
            if v > bestv: bestv = v
            if bestv == len(S): break
        return bestv
    return rec(tuple(Sigma), (), t)
cases = []
for r, name, Sig in ((5, "interval w=3", [0, 1, 2]), (5, "all Z/5", [0, 1, 2, 3, 4]), (7, "interval w=4", [0, 1, 2, 3]), (7, "weight m=2 h=1", [1, 2]), (7, "all Z/7", list(range(7)))):
    for t in (1, 2, 3):
        if r == 7 and t == 3 and len(Sig) > 4: continue
        v = best(r, Sig, t); assert v <= min(len(Sig), math.comb(t, 2) + 1), (r, name, t, v); cases.append((r, name, t, v, min(len(Sig), math.comb(t, 2) + 1)))
d = {(r, n, t): v for r, n, t, v, _ in cases}
assert d[(7, "interval w=4", 2)] == 2 and d[(7, "interval w=4", 2)] < 4      # inst_interval_7: two queries cannot solve all four secrets
assert d[(5, "all Z/5", 3)] == 4 and d[(5, "interval w=3", 3)] == 3
print(json.dumps({"ok": True, "embedding_checks": checked, "exhaustive_cases": len(cases), "cases": cases, "seconds": round(time.time() - t0, 1)}))

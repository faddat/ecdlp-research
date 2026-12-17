# Engine A: bitmask points, precomputed pairwise equality masks, memo on canonical (C, restricted held functions)
import itertools, sys, math, time
def build(r, M):
    pts = list(itertools.product(range(r), repeat=M)); N = len(pts)
    forms = list(itertools.product(range(r), repeat=M + 1))     # (a_1..a_M, b)
    val = [[(sum(a * x for a, x in zip(f[:M], p)) + f[M]) % r for p in pts] for f in forms]
    return pts, forms, val
class EngineA:
    def __init__(s, r, M, mode):
        s.r, s.M, s.mode = r, M, mode            # mode 'guess' (count cells) or 'single' (count singleton cells)
        s.pts, s.forms, s.val = build(r, M); s.N = len(s.pts); s.F = len(s.forms)
        s.fid = {f: i for i, f in enumerate(s.forms)}
        # form value rows as tuples for hashing; eq masks computed lazily per (f,g)
        s.eq = {}
        s.memo = {}; s.nstates = 0
    def eqmask(s, f, g):
        k = (f, g) if f < g else (g, f)
        m = s.eq.get(k)
        if m is None:
            vf, vg = s.val[f], s.val[g]; m = 0
            for i in range(s.N):
                if vf[i] == vg[i]: m |= 1 << i
            s.eq[k] = m
        return m
    def split(s, C, f, held):
        parts = [C]
        for g in held:
            m = s.eqmask(f, g); new = []
            for P in parts:
                a = P & m; b = P & ~m
                if a: new.append(a)
                if b: new.append(b)
            parts = new
        return parts
    def leaf(s, C):
        if s.mode == 'guess': return 1
        return 1 if C & (C - 1) == 0 else 0
    def canon(s, C, held):
        idx = [i for i in range(s.N) if C >> i & 1]
        rs = set(tuple(s.val[g][i] for i in idx) for g in held)
        return rs, idx
    def V(s, C, held, t):
        # held: list of form ids (any); reduce to representatives per restriction to C
        idx = [i for i in range(s.N) if C >> i & 1]
        seen = {}; rep = []
        for g in held:
            key = tuple(s.val[g][i] for i in idx)
            if key not in seen: seen[key] = g; rep.append(g)
        if t == 0: return s.leaf(C)
        key = (C, frozenset(seen), t)
        if key in s.memo: return s.memo[key]
        s.nstates += 1
        best = None; cands = set()
        for f in range(s.F):
            fk = tuple(s.val[f][i] for i in idx)
            if fk in seen or fk in cands: continue          # same function on C as a held form, or as an earlier candidate
            cands.add(fk)
            parts = s.split(C, f, rep)
            if len(parts) == 1: continue
            tot = sum(s.V(P, rep + [f], t - 1) for P in parts)
            if best is None or tot > best: best = tot
        if best is None: best = s.V(C, rep, 0) if True else 0   # no informative query: value of the current partition
        s.memo[key] = best
        return best
    def solve(s, t):
        # free initial forms: 1 and n_1..n_M, observed (equalities among them are visible)
        init = [s.fid[tuple([0] * s.M + [1])]] + [s.fid[tuple(1 if j == i else 0 for j in range(s.M)) + (0,)] for i in range(s.M)]
        C = (1 << s.N) - 1; held = []; parts = [C]
        for f in init:
            new = []
            for P in parts:
                new += s.split(P, f, held)
            parts = new; held = held + [f]
        return sum(s.V(P, held, t) for P in parts)

# Engine B (independent): frozenset-of-tuples points, forms as (a,b), signature-by-evaluation, reversed form order, no bitmasks.
# brute(): NO memo, NO dedupe, NO pruning: every raw form (a,b) at every step, informative or not.

def runB(r, M, mode, tmax, brute=False):
    pts = tuple(itertools.product(range(r), repeat=M))
    forms = list(itertools.product(range(r), repeat=M + 1))
    def ev(f, p): return (sum(f[i] * p[i] for i in range(M)) + f[M]) % r
    one = tuple([0] * M + [1]); coord = [tuple(1 if j == i else 0 for j in range(M)) + (0,) for i in range(M)]
    def leaf(C): return 1 if (mode == 'guess' or len(C) == 1) else 0
    def branches(C, f, held):
        d = {}
        for p in C: d.setdefault(tuple(ev(f, p) == ev(g, p) for g in held), []).append(p)
        return [frozenset(v) for v in d.values()]
    memo = {}
    def V(C, held, t):
        if t == 0: return leaf(C)
        if brute:
            best = 0
            for f in reversed(forms):
                best = max(best, sum(V(B, held + [f], t - 1) for B in branches(C, f, held)))
            return best
        # restriction signature of held forms on C (sorted points) -> canonical key
        order = sorted(C)
        sig = frozenset(tuple(ev(g, p) for p in order) for g in held)
        key = (C, sig, t)
        if key in memo: return memo[key]
        best = None; seen = set(sig); rep = []
        reps = {}
        for g in held: reps.setdefault(tuple(ev(g, p) for p in order), g)
        repl = list(reps.values())
        for f in reversed(forms):
            fs = tuple(ev(f, p) for p in order)
            if fs in seen: continue
            seen.add(fs)
            bs = branches(C, f, repl)
            if len(bs) < 2: continue
            tot = sum(V(B, repl + [f], t - 1) for B in bs)
            if best is None or tot > best: best = tot
        if best is None: best = leaf_cells(C, repl)
        memo[key] = best; return best
    def leaf_cells(C, held): return leaf(C)
    out = {}
    init = [one] + coord
    for t in range(tmax + 1):
        parts = [frozenset(pts)]; held = []
        for f in init:
            parts = [B for P in parts for B in branches(P, f, held)]; held = held + [f]
        out[t] = sum(V(P, held, t) for P in parts)
    return out


import json, multiprocessing
EXPECT = {
 "guess":  {1: [2, 4, 5, 5, 5], 2: [5, 14, 25, 25, 25], 3: [15, 51, 121, 125, 125]},
 "single": {1: [1, 3, 5, 5, 5], 2: [1, 7, 25, 25, 25], 3: [1, 15, 117, 125, 125]}}
def job(j):
    kind, r, M, mode, tmax = j
    if kind == "A":
        E = EngineA(r, M, mode); res = [E.solve(t) for t in range(tmax + 1)]
    elif kind == "B":
        d = runB(r, M, mode, tmax, False); res = [d[t] for t in range(tmax + 1)]
    else:
        d = runB(r, M, mode, tmax, True); res = [d[t] for t in range(tmax + 1)]
    return (j, res)
def main():
    t0 = time.time(); r = 5
    jobs = []
    for mode in ("guess", "single"):
        for M in (1, 2, 3): jobs.append(("A", r, M, mode, 4))
        for M in (1, 2): jobs.append(("B", r, M, mode, 4))
        jobs.append(("B", r, 3, mode, 2))
        jobs.append(("X", r, 1, mode, 3)); jobs.append(("X", r, 2, mode, 2)); jobs.append(("X", r, 3, mode, 1))
    jobs.sort(key=lambda j: -(125 ** (j[2] - 1)) * (3 if j[0] == "B" else 1))
    with multiprocessing.Pool(min(4, multiprocessing.cpu_count())) as pool:
        out = pool.map(job, jobs, chunksize=1)
    ok = True; mism = []
    for (kind, rr, M, mode, tmax), res in out:
        if res != EXPECT[mode][M][:tmax + 1]: ok = False; mism.append((kind, M, mode, res))
    # M = 1 end-to-end: guess optimum equals min(r, C(t+2,2)+1)
    m1 = all(EXPECT["guess"][1][t] == min(r, math.comb(t + 2, 2) + 1) for t in range(5))
    got1 = [v for (j, res) in out if j[0] == "A" and j[2] == 1 and j[3] == "guess" for v in res]
    m1 = m1 and got1 == [min(r, math.comb(t + 2, 2) + 1) for t in range(5)]
    ok = ok and m1
    print(json.dumps({"ok": ok, "m1_formula": m1, "routes_checked": len(out), "mismatches": mism, "guess": EXPECT["guess"], "single": EXPECT["single"], "seconds": round(time.time() - t0, 1)}))
if __name__ == "__main__": main()

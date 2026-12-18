# Pure-Python exact engine (independent re-implementation of the model; mirrors fa.c semantics).
import sys
def make_engine(r, T, f, signed):
    memo = {}
    ops_cache = {}
    def ops(L):
        if L not in ops_cache:
            o = []
            for j in range(L):
                for k in range(L):
                    for s in ((1, -1) if signed else (1,)):
                        if s == 1 and k < j: continue
                        if s == -1 and k == j: continue
                        o.append((j, k, s))
            ops_cache[L] = o
        return ops_cache[L]
    def children(state, L, j, k, s):
        # state: tuple of (n, vals, faults) with vals tuple; returns dict sig -> {(n,vals'): minfaults}
        ch = {}
        for (n, vals, fl) in state:
            t = (vals[j] + s * vals[k]) % r
            for w in range(r):
                if w == t: nf = fl
                elif fl < f: nf = fl + 1
                else: continue
                sig = vals.index(w) if w in vals else L
                d = ch.setdefault(sig, {})
                key = (n, vals + (w,))
                if key not in d or nf < d[key]: d[key] = nf
        return ch
    def solvable(state, L, left, choice=None):
        secs = {p[0] for p in state}
        if len(secs) <= 1: return True
        if left == 0: return False
        key = (state, left)
        v = memo.get(key)
        if v is not None: return v[0]
        res = False; best = None
        for op in ops(L):
            ch = children(state, L, *op)
            kids = []
            for sig, d in ch.items():
                st = tuple(sorted((n, v, fl) for (n, v), fl in d.items()))
                kids.append((-len({p[0] for p in st}), sig, st))
            kids.sort()
            if all(len({p[0] for p in st}) <= 1 or solvable(st, L + 1, left - 1) for _, _, st in kids):
                res = True; best = op; break
        memo[key] = (res, best)
        return res
    def set_state(N):
        a = tuple(sorted((n, (1 % r, n), 0) for n in N if n != 1 % r)); b = tuple((n, (1 % r, n), 0) for n in N if n == 1 % r)
        return a, b
    def set_solvable(N):
        a, b = set_state(N)
        return solvable(a, 2, T) and solvable(b, 2, T)
    return set_solvable, memo, solvable, children, set_state
def kmax(r, T, f, signed):
    ss, memo, *_ = make_engine(r, T, f, signed)
    solv = {0: True}; best = 1; levels = [r]
    cur = [(n,) for n in range(r)]
    curset = set(cur)
    while True:
        nxt = []
        for S in cur:
            for n in range(S[-1] + 1, r):
                C = S + (n,)
                if all(C[:i] + C[i+1:] in curset for i in range(len(C))): nxt.append(C)
        good = [C for C in nxt if ss(C)]
        if not good: break
        levels.append(len(good)); cur = good; curset = set(good); best = len(good[0])
    return best, levels, cur
if __name__ == "__main__":
    import time
    r, T, f, s = map(int, sys.argv[1:5]); t = time.time()
    print(r, T, f, s, kmax(r, T, f, bool(s))[:2], "%.1fs" % (time.time() - t))

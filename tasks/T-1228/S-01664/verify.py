#!/usr/bin/env python3
"""T-1228 verifier (stdlib only): exact optimum of the one-more DL game in the oracle model of OneMoreDL.lean,
computed by exhaustive dynamic programming over all adaptive strategies for small (r, n, q, t, h), compared with
the proved bounds  winners <= r^q * F(m, t, h)  (Model B)  and  winners <= r^q  (Model A, t = 0).
Concrete model: secrets x in Z_r^n; held forms = affine forms d + c.x (initially P=(1,0..0) and x_i);
DL call on a held form returns its value at x; group query creates a new form f and returns the index of the first
held form equal to it at x (hit) or none; at most h hits per path (more hits = loss)."""
import sys, json, itertools, time
from fractions import Fraction
from functools import lru_cache
t0 = time.time()
def F(m, t, h):
    if h == 0 or t == 0: return 1
    return F(m, t - 1, h) + m * F(m, t - 1, h - 1)
def solve(r, n, q, t, h):
    pts = list(itertools.product(range(r), repeat=n))
    forms = list(itertools.product(range(r), repeat=n + 1))
    def ev(f, x): return (f[0] + sum(c * xi for c, xi in zip(f[1:], x))) % r
    H0 = tuple(sorted([(1,) + (0,) * n] + [(0,) + tuple(1 if i == j else 0 for i in range(n)) for j in range(n)]))
    ids = {p: i for i, p in enumerate(pts)}
    evt = {f: tuple(ev(f, x) for x in pts) for f in forms}
    @lru_cache(maxsize=None)
    def V(S, H, q, t, h):
        if not S: return 0
        best = 1  # guess a point
        if q > 0:
            for f in H:
                e = evt[f]; parts = {}
                for i in S: parts.setdefault(e[i], []).append(i)
                if len(parts) == 1 and False: continue
                v = sum(V(frozenset(p), H, q - 1, t, h) for p in parts.values())
                if v > best: best = v
        if t > 0:
            for f in forms:
                if f in H: continue
                e = evt[f]; none = []; hit = {}
                for i in S:
                    for j, g in enumerate(H):
                        if evt[g][i] == e[i]: hit.setdefault(j, []).append(i); break
                    else: none.append(i)
                H2 = tuple(sorted(H + (f,)))
                v = V(frozenset(none), H2, q, t - 1, h)
                if h > 0:
                    for lst in hit.values(): v += V(frozenset(lst), H2, q, t - 1, h - 1)
                if v > best: best = v
        return best
    return V(frozenset(range(len(pts))), H0, q, t, h), len(pts)
CASES = [(2, 2, 1, 0, 0), (3, 2, 1, 0, 0), (5, 2, 1, 0, 0), (3, 2, 1, 1, 0), (3, 2, 1, 1, 1), (5, 2, 1, 1, 0), (5, 2, 1, 1, 1),
         (3, 2, 1, 2, 0), (3, 2, 1, 2, 1), (3, 2, 1, 2, 2), (5, 2, 1, 2, 1), (5, 2, 1, 2, 2), (7, 2, 1, 1, 1),
         (3, 3, 2, 0, 0), (3, 3, 2, 1, 0), (3, 3, 2, 1, 1), (2, 3, 2, 2, 1), (2, 3, 2, 2, 2)]
out = []; ok = True
for (r, n, q, t, h) in CASES:
    w, N = solve(r, n, q, t, h)
    m = n + t  # at most n+1 initial + (t-1) created held forms when a group query is issued
    bound = r ** q * F(m, t, h)
    row = dict(r=r, n=n, q=q, t=t, h=h, winners=w, secrets=N, prob=str(Fraction(w, N)), bound=str(Fraction(min(bound, N), N)),
               within=w <= bound)
    if t == 0: row["model_A_bound_r^q"] = r ** q; row["within"] &= w <= r ** q
    if n == q + 1 and t == 0: row["equals_1_over_r"] = (Fraction(w, N) == Fraction(1, r)); row["within"] &= row["equals_1_over_r"]
    ok &= row["within"]; out.append(row)
# exact optimum rises above 1/r once collisions are allowed (so the h = 0 restriction is needed)
rise = [x for x in out if x["n"] == x["q"] + 1 and x["t"] > 0 and x["h"] > 0 and Fraction(x["winners"], x["secrets"]) > Fraction(1, x["r"])]
res = dict(ok=bool(ok and rise), cases=len(out), all_within_bound=ok, exact_above_one_over_r_with_hits=len(rise) > 0,
           seconds=round(time.time() - t0, 1), no_sub_sqrt_claim=True)
print(json.dumps(res, separators=(",", ":")))
if "--table" in sys.argv:
    for x in out: print(x)

#!/usr/bin/env python3
"""T-1204 verifier (stdlib only). Checks every witness and every optimality certificate.
Usage: python3 verify.py [--full]   (--full also re-runs the W=41, m=10 exhaustive ruler search, ~2 min)"""
import json, math, sys, time
from math import comb, isqrt
t0 = time.time()
WS = [5, 7, 11, 13, 17, 23, 31, 41]
def ceil_sqrt_int(n):  # exact ceil(sqrt(n))
    s = isqrt(n); return s if s * s == n else s + 1

# ---------- (a) bipartite pure shifts: T*_bip(W) = ceil(2 sqrt W) ----------
# lower bound: |A-B| <= |A||B| <= T^2/4, so T^2 >= 4W.  witness: A={0..a-1}, B={0,-a,..,-a(b-1)}
def min_T_bip(W):
    T = 1
    while T * T < 4 * W: T += 1      # smallest T with T^2 >= 4W  (= ceil(2 sqrt W))
    return T
bip = {}
for W in WS:
    T = min_T_bip(W)
    best = None
    for a in range(1, T):
        b = T - a
        if a * b >= W: best = (a, b); break
    a, b = best
    A = list(range(a)); B = [-a * j for j in range(b)]
    cov = {x - y for x in A for y in B}
    ok = all(w in cov for w in range(W)) and len(A) + len(B) == T and (T - 1) ** 2 < 4 * W
    bip[W] = dict(T=T, a=a, b=b, ok=ok, ratio=round(T / math.sqrt(W), 4))

# ---------- (b) negation-symmetric bipartite: T*_sym(W) = ceil(sqrt(2W)) ----------
# lower bound: |(A-B) u (-A-B)| <= 2|A||B| <= T^2/2.  witnesses found by exhaustive search (symdfs.c)
SYM = {
 5: ([-1], [-1, -2, -5]), 7: ([-3, -1], [-3, -4]), 11: ([-4, -1], [-4, -5, -6]),
 13: ([-6, -2], [-6, -7, -8, -9]), 17: ([-7, -4, -1], [-7, -8, -9]),
 23: ([-10, -6, -2], [-10, -11, -12, -13]), 31: ([-14, -10, -6, -2], [-14, -15, -16, -17]),
 41: ([-17, -10, -3], [-17, -18, -19, -20, -21, -22, -23])}
sym = {}
for W in WS:
    A, B = SYM[W]; T = len(A) + len(B)
    cov = {x - y for x in A for y in B} | {-x - y for x in A for y in B}
    lb = ceil_sqrt_int(2 * W)   # smallest T with T^2 >= 2W
    ok = all(w in cov for w in range(W)) and T == lb and (T - 1) ** 2 < 2 * W
    sym[W] = dict(T=T, A=A, B=B, ok=ok, ratio=round(T / math.sqrt(W), 4))

# ---------- (c) single-set difference basis (sparse ruler), A subset [0,W-1] ----------
RUL = {5: [0,1,2,4], 7: [0,1,4,6], 11: [0,1,2,3,6,10], 13: [0,1,2,3,8,12], 17: [0,1,2,3,8,12,16],
       23: [0,1,2,3,8,13,18,22], 31: [0,1,2,3,4,5,11,18,24,30], 41: [0,1,2,3,4,10,17,24,29,35,40]}
def ruler_exists(L, M):
    """exhaustive: is there A subset [0,L], 0,L in A, |A|<=M, A-A covers 1..L ?  branch on smallest missing d."""
    full = ((1 << (L + 1)) - 2)
    marks = [0, L]
    def dfs(cov):
        n = len(marks)
        if cov == full: return True
        if n >= M: return False
        unc = bin(full & ~cov).count("1")
        rem = M - n
        if unc > sum(n + k for k in range(rem)): return False
        d = 1
        while (cov >> d) & 1: d += 1
        seen = set()
        for m in list(marks):
            for x in (m + d, m - d):
                if 0 <= x <= L and x not in marks and x not in seen:
                    seen.add(x); c2 = cov
                    for y in marks: c2 |= 1 << abs(y - x)
                    marks.append(x)
                    if dfs(c2): marks.pop(); return True
                    marks.pop()
        if n + 2 <= M:
            for x in range(1, L - d):
                y = x + d
                if x in marks or y in marks: continue
                c2 = cov | (1 << d)
                for z in marks: c2 |= (1 << abs(z - x)) | (1 << abs(z - y))
                marks.extend((x, y))
                if dfs(c2): del marks[-2:]; return True
                del marks[-2:]
        return False
    return dfs(1 << L)
full_run = "--full" in sys.argv
rul = {}
for W in WS:
    A = RUL[W]; L = W - 1; m = len(A)
    diffs = {x - y for x in A for y in A if x > y}
    wit = all(d in diffs for d in range(1, W)) and min(A) >= 0 and max(A) <= L
    counting = 1 + m * (m - 1) // 2 >= W and 1 + (m - 1) * (m - 2) // 2 < W   # R25.1 bound is tight at m or m-1 only
    if W == 41 and not full_run:
        lower = "literature+C-run"   # exhaustive C search (8,754,045 nodes) shows 10 marks impossible
    else:
        lower = not ruler_exists(L, m - 1)
    rul[W] = dict(marks=m, A=A, witness_ok=wit, lower_bound_certified=lower if lower is not False else False,
                  ratio=round(m / math.sqrt(W), 4), over_sqrt2W=round(m / math.sqrt(2 * W), 4))

# Wichmann rulers W(r,s): segments 1^r, r+1, (2r+1)^r, (4r+3)^s, (2r+2)^(r+1), 1^r ; marks 4r+s+3
def wichmann(r, s):
    seg = [1]*r + [r+1] + [2*r+1]*r + [4*r+3]*s + [2*r+2]*(r+1) + [1]*r
    pos = [0]
    for g in seg: pos.append(pos[-1] + g)
    return pos
wich = {}
for W in WS:
    best = None
    for r in range(0, 8):
        for s in range(0, 12):
            pos = wichmann(r, s); L = pos[-1]
            if L >= W - 1:
                d = {x - y for x in pos for y in pos if x > y}
                if all(k in d for k in range(1, L + 1)):
                    if best is None or len(pos) < best[0]: best = (len(pos), r, s, L)
    wich[W] = dict(marks=best[0], r=best[1], s=best[2], L=best[3], opt_marks=rul[W]["marks"])

# ---------- (d) general affine forms: f(n) = a + b n over Z_r, base forms 1 and n, T extra forms ----------
# every pair of distinct-slope forms has exactly one root; so #roots <= C(T+2,2).
# strict: need C(T+2,2) >= W ; with the free final guess: C(T+2,2)+1 >= W.
AFF = [  # (W, r, G, T, forms)
 (5,17,0,2,[[0,0],[4,16]]), (5,17,1,2,[[0,0],[2,8]]), (5,19,0,2,[[0,0],[4,18]]), (5,19,1,2,[[0,0],[2,9]]),
 (7,23,0,3,[[0,0],[0,12],[6,22]]), (7,23,1,2,[[0,6],[14,17]]), (7,29,0,3,[[0,0],[0,15],[6,28]]), (7,29,1,2,[[0,5],[16,26]]),
 (11,37,0,4,[[0,0],[0,28],[21,9],[23,18]]), (11,37,1,3,[[0,15],[32,22],[36,29]]),
 (11,41,0,4,[[0,0],[0,21],[4,20],[33,10]]), (11,41,1,3,[[0,6],[19,32],[32,2]])]
def is_prime(n): return n > 1 and all(n % q for q in range(2, isqrt(n) + 1))
aff = []
for W, r, G, T, forms in AFF:
    assert is_prime(r) and r > 3 * W
    F = [(1, 0), (0, 1)] + [tuple(f) for f in forms]
    roots = set()
    for i in range(len(F)):
        for j in range(i + 1, len(F)):
            db = (F[i][1] - F[j][1]) % r
            if db: roots.add(((F[j][0] - F[i][0]) * pow(db, -1, r)) % r)
    unc = [w for w in range(W) if w not in roots]
    tmin = 1
    while comb(tmin + 2, 2) + G < W: tmin += 1      # counting lower bound
    aff.append(dict(W=W, r=r, guess=G, T=T, T_lower=tmin, covers=len(unc) <= G, exact=(T == tmin), forms=forms))

summary = dict(
    bip_ok=all(v["ok"] for v in bip.values()),
    sym_ok=all(v["ok"] for v in sym.values()),
    ruler_witness_ok=all(v["witness_ok"] for v in rul.values()),
    ruler_lower_ok=all(v["lower_bound_certified"] in (True, "literature+C-run") for v in rul.values()),
    aff_ok=all(v["covers"] and v["exact"] for v in aff),
)
summary["bip_T"] = {W: bip[W]["T"] for W in WS}
summary["sym_T"] = {W: sym[W]["T"] for W in WS}
summary["ruler_marks"] = {W: rul[W]["marks"] for W in WS}
summary["wichmann_marks"] = {W: wich[W]["marks"] for W in WS}
summary["aff_T_strict"] = {f'{a["W"]}@{a["r"]}': a["T"] for a in aff if a["guess"] == 0}
summary["aff_T_guess"] = {f'{a["W"]}@{a["r"]}': a["T"] for a in aff if a["guess"] == 1}
summary["ok"] = all(summary[k] for k in ("bip_ok", "sym_ok", "ruler_witness_ok", "ruler_lower_ok", "aff_ok"))
summary["seconds"] = round(time.time() - t0, 1)
summary["no_sub_sqrt_claim"] = True
print(json.dumps(summary, separators=(",", ":")))
if "--table" in sys.argv:
    for W in WS: print(W, bip[W]["T"], sym[W]["T"], rul[W]["marks"], wich[W], rul[W]["ratio"])

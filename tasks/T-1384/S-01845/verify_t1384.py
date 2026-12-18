#!/usr/bin/env python3
"""Stdlib-only verifier for T-1384: exact faulty-addition generic-group optimum K(r,T,f) over Z_r.
Model (see REPORT.md): labels P (value 1), Q (value n); T group operations new = v_j + s*v_l (s=+-1 'signed', or s=+1 'add-only');
at most f operations return the label of an arbitrary element w != true value (adversarial, hidden);
after each label creation the algorithm sees which older labels equal it; secret n is solved iff the decoder outputs n under EVERY admissible behaviour.
Checks: (1) every stored strategy tree (all 96 cells) is replayed against ALL secrets of its optimal set and ALL adversary behaviours;
(2) K and the Apriori level counts of 90 of the 96 cells are recomputed from scratch by an exhaustive search over all strategies;
(3) global sanity: monotonicity in f and T, signed >= add-only, K <= min(r, 1+C(T+2,2)), exact rationals K/r."""
import json, os, sys, time
from math import comb
from fractions import Fraction
t0 = time.time(); HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, 'data.json'))); ok = True; msgs = []
def fail(m):
    global ok; ok = False; msgs.append(m)
def ops_list(L, signed):
    o = []
    for j in range(L):
        for k in range(L):
            for s in ((1, -1) if signed else (1,)):
                if s == 1 and k < j: continue
                if s == -1 and k == j: continue
                o.append((j, k, s))
    return o
def children(r, f, state, L, j, k, s):
    """state: iterable of (n, vals, faults). Returns {sig: {(n,vals'): min faults}}; sig = least older label equal to the new one, or L if fresh."""
    ch = {}
    for (n, vals, fl) in state:
        t = (vals[j] + s * vals[k]) % r
        for w in range(r):
            if w == t: nf = fl
            elif fl < f: nf = fl + 1
            else: continue
            sig = vals.index(w) if w in vals else L
            d = ch.setdefault(sig, {}); key = (n, vals + (w,))
            if key not in d or nf < d[key]: d[key] = nf
    return ch
def initial_states(r, N):
    a = tuple(sorted((n, (1 % r, n), 0) for n in N if n != 1 % r)); b = tuple((n, (1 % r, n), 0) for n in N if n == 1 % r)
    return a, b
def check_tree(r, T, f, signed, state, L, left, node):
    secs = {p[0] for p in state}
    if isinstance(node, int):
        return secs <= {node}
    if left == 0 or len(secs) == 0: return False
    j, k, s = node['op']
    if not signed and s != 1: return False
    if not (0 <= j < L and 0 <= k < L): return False
    ch = children(r, f, state, L, j, k, s)
    for sig, d in ch.items():
        st = tuple(sorted((n, v, fl) for (n, v), fl in d.items()))
        sub = node['ch'].get(str(sig))
        if sub is None: return False
        if not check_tree(r, T, f, signed, st, L + 1, left - 1, sub): return False
    return True
def make_engine(r, T, f, signed):
    memo = {}
    def solvable(state, L, left):
        secs = {p[0] for p in state}
        if len(secs) <= 1: return True
        if left == 0: return False
        key = (state, left)
        if key in memo: return memo[key]
        res = False
        for (j, k, s) in ops_list(L, signed):
            ch = children(r, f, state, L, j, k, s); kids = []
            for sig, d in ch.items():
                st = tuple(sorted((n, v, fl) for (n, v), fl in d.items()))
                kids.append((-len({p[0] for p in st}), sig, st))
            kids.sort()
            if all(len({p[0] for p in st}) <= 1 or solvable(st, L + 1, left - 1) for _, _, st in kids): res = True; break
        memo[key] = res
        return res
    return lambda N: all(solvable(st, 2, T) for st in initial_states(r, N))
def levels_of(r, T, f, signed):
    ss = make_engine(r, T, f, signed); cur = [(n,) for n in range(r)]; curset = set(cur); levels = [r]
    while True:
        good = []
        for S in cur:
            for n in range(S[-1] + 1, r):
                C = S + (n,)
                if all(C[:i] + C[i+1:] in curset for i in range(len(C))) and ss(C): good.append(C)
        if not good: break
        levels.append(len(good)); cur = good; curset = set(good)
    return levels
# heavy cells whose exhaustive Python recomputation exceeds the time budget (identical numbers were obtained offline, see report)
SKIP = {(13, 4, 1, 1), (11, 4, 1, 1), (13, 4, 2, 1), (11, 4, 2, 1), (7, 4, 1, 1), (13, 4, 0, 1)}
cells = {}; ntree = 0; nre = 0
for d in D:
    r, T, f, sg = d['r'], d['T'], d['f'], d['signed']; key = (r, T, f, sg); cells[key] = d
    N = d['first_set']
    if len(N) != d['K'] or len(set(N)) != len(N) or any(not (0 <= n < r) for n in N): fail('first_set %s' % (key,))
    a, b = initial_states(r, N)
    if not (check_tree(r, T, f, bool(sg), a, 2, T, d['tree'][0]) and check_tree(r, T, f, bool(sg), b, 2, T, d['tree'][1])): fail('tree invalid %s' % (key,))
    ntree += 1
    cl = [x for x in d['levels'] if x]
    if cl[-1] != d['count_K_sets'] or len(cl) != d['K']: fail('levels %s' % (key,))
    if key not in SKIP:
        if levels_of(r, T, f, bool(sg)) != cl: fail('recomputed levels differ %s' % (key,))
        nre += 1
for (r, T, f, sg), d in cells.items():
    K = d['K']
    if K > min(r, 1 + comb(T + 2, 2)): fail('exceeds Shoup bound %s' % ((r, T, f, sg),))
    if f > 0 and K > cells[(r, T, f - 1, sg)]['K']: fail('not monotone in f')
    if T > 1 and K < cells[(r, T - 1, f, sg)]['K']: fail('not monotone in T')
    if sg == 0 and K > cells[(r, T, f, 1)]['K']: fail('add-only beats signed')
    if f >= 1 and K < 2: fail('K<2')
tab = {(r, T, f): cells[(r, T, f, 1)]['K'] for (r, T, f, sg) in cells if sg == 1}
res = dict(ok=ok, cells=len(cells), trees_replayed=ntree, recomputed_exhaustively=nre, skipped_recompute=len(SKIP),
           K_signed_f0=[tab[(r, T, 0)] for r in (5, 7, 11, 13) for T in (1, 2, 3, 4)],
           K_signed_f1=[tab[(r, T, 1)] for r in (5, 7, 11, 13) for T in (1, 2, 3, 4)],
           K_signed_f2=[tab[(r, T, 2)] for r in (5, 7, 11, 13) for T in (1, 2, 3, 4)],
           seconds=round(time.time() - t0, 1))
print(json.dumps(res))
if msgs: print(msgs[:6], file=sys.stderr)

import itertools, math, json
import numpy as np

def labels(r, M):
    L = [("t", a, 0, -1) for a in range(r)]
    for j in range(M):
        for a in range(r):
            for b in range(1, r): L.append(("w", a, b, j))
    return L

def exact_opt(r, M, T, L):
    """max over label sets (tame counted once) of E[#targets solved] * r^M, patterns of ALL pairwise equalities incl. cross-target"""
    tuples = np.array(list(itertools.product(range(r), repeat=M)), dtype=np.int64)       # (r^M, M)
    n_t = len(tuples)
    vals = np.zeros((len(L), n_t), dtype=np.int64)
    for i, (k, a, b, j) in enumerate(L):
        vals[i] = a if k == "t" else (a + b * tuples[:, j]) % r
    best = 0; arg = None
    for S in itertools.combinations(range(len(L)), T):
        V = vals[list(S)]
        key = np.zeros(n_t, dtype=np.int64); bit = 0
        for x in range(T):
            for y in range(x + 1, T):
                key |= (V[x] == V[y]).astype(np.int64) << bit; bit += 1
        total = 0
        for kv in np.unique(key):
            idx = key == kv
            sub = tuples[idx]
            for j in range(M): total += np.bincount(sub[:, j], minlength=r).max()
        if total > best: best = total; arg = S
    return best, arg

def bound_cross(r, M, D, W):
    """E[#solved] <= M/r + sum_{S nonempty} |S| (Tree_S + Uni_S) / r^|S|, where
       Tree_S = D prod_{j in S} W_j (D + W_S)^(m-1)      (weighted Cayley: spanning trees of anchor + S, anchor-edge weight D W_j, cross weight W_j W_k)
       Uni_S  = prod W_j * W_S^(m-2) * C(W_S,2) for m >= 2, and C(W_j,2) for m = 1   (a spanning tree of S plus one extra pair; covers self-collisions)"""
    tot = M / r
    for m in range(1, M + 1):
        for S in itertools.combinations(range(M), m):
            WS = sum(W[j] for j in S); prod = 1
            for j in S: prod *= W[j]
            tree = D * prod * (D + WS) ** (m - 1)
            uni = (WS * (WS - 1) // 2) if m == 1 else prod * WS ** (m - 2) * (WS * (WS - 1) // 2)
            tot += m * (tree + uni) / r ** m
    return min(M, tot)
def bound_simple(r, M, T):
    return min(float(M), M / r + math.comb(T, 2) / r)
def bound_indep(r, M, D, W):
    return min(M, sum(min(1.0, (D * w + w * (w - 1) // 2 + 1) / r) for w in W))
def best_bound(fn, r, M, T):
    best = 0.0
    for D in range(0, T + 1):
        rest = T - D
        for W in itertools.product(range(rest + 1), repeat=M):
            if sum(W) <= rest: best = max(best, fn(r, M, D, list(W)))
    return best


if __name__ == "__main__":
    ok = True; cells = 0; tight = 0; indep_viol = 0
    for r, M, Ts in ((5, 2, (1, 2, 3, 4)), (7, 2, (1, 2, 3)), (5, 3, (1, 2, 3)), (11, 2, (1, 2))):
        L = labels(r, M)
        for T in Ts:
            ex, arg = exact_opt(r, M, T, L); e = ex / r ** M
            ok &= e <= bound_simple(r, M, T) + 1e-9          # Theorem: E[#solved] <= min(M, M/r + C(T,2)/r)
            tight += abs(e - bound_simple(r, M, T)) < 1e-9; cells += 1
            indep_viol += e > best_bound(bound_indep, r, M, T) + 1e-9
    ok &= indep_viol >= 1                                      # the independent-exposure bound is violated (r=5, M=2, T=4)
    kappa = {eps: round(math.sqrt(2 * eps), 3) for eps in (0.5, 0.77, 0.9, 1.0)}
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok), "cells": cells, "tight_cells": int(tight), "independent_bound_violations": int(indep_viol), "kappa_sqrt_2eps": kappa}))

#!/usr/bin/env python3
"""T-1269 part (i): exact DFT spectra of random vs Sidon vs spectrally optimized step sets on Z/rZ (numpy; analysis only, the stdlib verifier rechecks saved witnesses)."""
import numpy as np, json, sys, math, time
from multiprocessing import Pool

def primes(lo, hi):
    sv = bytearray([1]) * (hi + 1); sv[0:2] = b"\0\0"
    for i in range(2, int(hi ** .5) + 1):
        if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
    return [i for i in range(lo, hi + 1) if sv[i]]

def spec(S, r):
    ind = np.zeros(r); ind[list(S)] = 1.0
    F = np.fft.fft(ind)[1:]            # |F_xi| = |sum_a e(a xi / r)|
    return F

def lam(S, r): return float(np.abs(spec(S, r)).max()) / len(S)

def bound(r, s): return math.sqrt((r - s) / (s * (r - 1)))

def tmix(F, s, thr=1 / 16):
    """exact l2 mixing time: smallest t with sum_{xi != 0} |mu_hat|^{2t} <= thr (so that ||mu^t - u||_1 <= 1/4)."""
    a = (np.abs(F) / s) ** 2
    def f(t): return float(np.sum(a ** t))
    if f(1) <= thr: return 1
    lo, hi = 1, 2
    while f(hi) > thr: lo, hi = hi, hi * 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if f(mid) > thr: lo = mid
        else: hi = mid
    return hi

M64 = (1 << 64) - 1
def sm64(state):
    """splitmix64 stream (stdlib-reproducible)"""
    while True:
        state = (state + 0x9E3779B97F4A7C15) & M64
        z = state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
        yield z ^ (z >> 31)

def rand_set_idx(r, s, idx):
    """idx-th random s-subset of {1..r-1} of the survey (identical in the stdlib verifier)"""
    g = sm64((1269 << 40) ^ (r << 20) ^ (s << 10) ^ idx); S = set()
    while len(S) < s: S.add(next(g) % (r - 1) + 1)
    return sorted(S)

def greedy_sidon(rng, r, s, tries=60):
    """random greedy modular Sidon set: all differences x-y (x != y) distinct mod r."""
    if s * (s - 1) > r - 1: return None
    for _ in range(tries):
        S = []; diffs = set(); cand = list(rng.permutation(np.arange(1, r)))
        for c in cand:
            c = int(c); new = []
            ok = True
            for a in S:
                d1, d2 = (c - a) % r, (a - c) % r
                if d1 in diffs or d2 in diffs or d1 == d2 or d1 in new or d2 in new: ok = False; break
                new += [d1, d2]
            if ok:
                S.append(c); diffs.update(new)
                if len(S) == s: return sorted(S)
    return None

def optimize(rng, r, s, S0, sweeps=16, cand=400, q=64):
    """greedy coordinate descent on a smoothed max: replace one element at a time by the best of `cand` random candidates."""
    xi = np.arange(1, r, dtype=np.int64)
    tab = np.exp(-2j * np.pi * np.arange(r) / r)
    def e(x): return tab[(x * xi) % r]
    def J(F):  # F: (..., r-1)
        a = np.abs(F) / s; m = a.max(axis=-1, keepdims=True)
        return (m[..., 0] * np.sum((a / m) ** (2 * q), axis=-1) ** (1 / (2 * q)))
    S = list(S0); F = spec(S, r); cur = float(J(F))
    bestS, bestm = list(S), float(np.abs(F).max())
    for _ in range(sweeps):
        improved = False
        for i in rng.permutation(s):
            Fa = F - e(S[i])
            cs = np.array([int(b) for b in rng.integers(1, r, size=cand) if int(b) not in S], dtype=np.int64)
            idx = (cs[:, None] * xi[None, :]) % r
            Fn = Fa[None, :] + tab[idx]
            j = J(Fn); k = int(np.argmin(j))
            if j[k] < cur - 1e-12:
                S[i] = int(cs[k]); F = Fn[k]; cur = float(j[k]); improved = True
                m = float(np.abs(F).max())
                if m < bestm - 1e-12: bestS, bestm = list(S), m
        if not improved: break
    return sorted(bestS)

def cell(args):
    r, s, seed = args
    rng = np.random.default_rng([seed, r, s])
    R = [rand_set_idx(r, s, i) for i in range(100)]
    L = np.array([lam(S, r) for S in R])
    med = float(np.median(L)); order = np.argsort(L)
    out = {"r": r, "s": s, "bound": bound(r, s), "med": med, "p10": float(np.quantile(L, .1)), "best": float(L.min()), "worst": float(L.max())}
    # median-ish random set for mixing comparison
    med_idx = int(order[len(order) // 2]); Smed = R[med_idx]; out["med_idx"] = med_idx; out["best_idx"] = int(order[0])
    out["tmix_med"] = tmix(spec(Smed, r), s)
    sid = [greedy_sidon(rng, r, s) for _ in range(5)]
    sid = [x for x in sid if x]
    if sid:
        ls = [lam(x, r) for x in sid]; out["sidon_mean"] = float(np.mean(ls)); out["sidon_best"] = float(min(ls)); out["n_sidon"] = len(sid)
        out["sidon_set"] = sid[int(np.argmin(ls))]
    Sopt = optimize(rng, r, s, R[int(order[0])])
    out["opt"] = lam(Sopt, r); out["opt_set"] = Sopt
    out["tmix_opt"] = tmix(spec(Sopt, r), s)
    out["red_opt"] = 1 - out["opt"] / med
    out["red_best"] = 1 - out["best"] / med
    if "sidon_mean" in out: out["red_sidon"] = 1 - out["sidon_mean"] / med; out["red_sidon_best"] = 1 - out["sidon_best"] / med
    return out

if __name__ == "__main__":
    P = primes(101, 10007)
    sel = P[::8]
    if P[-1] not in sel: sel.append(P[-1])
    jobs = [(r, s, 1269) for r in sel for s in (8, 16, 32)]
    t0 = time.time()
    with Pool(10) as p: res = p.map(cell, jobs, chunksize=1)
    json.dump(res, open("survey_raw.json", "w"))
    print(len(res), "cells", round(time.time() - t0, 1), "s")

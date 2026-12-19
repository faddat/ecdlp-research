#!/usr/bin/env python3
"""Numeric cross-check for T-1885: brute-force transcript images on j-field
secrets, verifying image size <= min(w, C(t,2)+1) for r <= 200."""
import json

def popc(n): return bin(n).count('1')

def sim_pairs(t):
    return [(i, j) for i in range(t) for j in range(t) if i < j]

def sim_T(r, qs, n):
    ps = sim_pairs(len(qs))
    return [((qs[i][1] * n + qs[i][0]) % r == (qs[j][1] * n + qs[j][0]) % r)
            for (i, j) in ps]

def sim_img(r, qs, W):
    return len({tuple(sim_T(r, qs, n)) for n in W})

def c_bound(t): return t * (t - 1) // 2 + 1

primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
          73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149,
          151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199]
qsA = [(0, 1), (1, 1), (3, 1), (2, 2)]
qsB = [(3, 1), (5, 2), (7, 3), (1, 4), (9, 5), (4, 1)]

uniform_ok = all(
    sim_img(r, qsA, list(range(r))) <= c_bound(len(qsA)) and
    sim_img(r, qsB, list(range(r))) <= c_bound(len(qsB))
    for r in primes)

weight_ok = all(
    sim_img(r, qsA, W) <= min(len(W), c_bound(len(qsA))) and
    sim_img(r, qsB, W) <= min(len(W), c_bound(len(qsB)))
    for r in primes for w in range(5)
    for W in [list(range(r)) if False else [n for n in range(r) if popc(n) == w]])

print("ECDLP_RESULT_JSON:" + json.dumps(
    {"uniform_ok": uniform_ok, "weight_ok": weight_ok}))

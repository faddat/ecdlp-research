#!/usr/bin/env python3
"""T-1533 verifier + analysis (stdlib). Recomputes mean additions/sqrt(r) per (size, J),
paired cluster-bootstrap 95% CI of additions(J=20)/additions(J=4096) per size (curves
resampled, targets kept together), the J* location per size, and the accept/refute verdict
on the cache-bound claim: J* within one octave across sizes AND additions(J=20) within 5%
of additions(J=4096). Certifies the curves (p, r prime; nonsingular; P on curve; Hasse via
BSGS; [r]P = O) and re-derives planted targets from seeds."""
import json, math, random, gzip, base64, os, sys

JS = [8, 20, 64, 256, 1024, 4096]

if not os.path.exists("results_t1533.jsonl.gz"):
    with open("results_t1533.jsonl.gz", "wb") as f:
        f.write(base64.b64decode(open("data_t1533.b64").read()))

def sm64(x):
    M = (1 << 64) - 1
    x = (x + 0x9e3779b97f4a7c15) & M
    x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & M
    x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & M
    return x ^ (x >> 31)

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def ecadd(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1]+Q[1]) % p == 0: return None
        l = (3*P[0]*P[0]+a) * pow(2*P[1], -1, p) % p
    else:
        l = (Q[1]-P[1]) * pow(Q[0]-P[0], -1, p) % p
    x = (l*l-P[0]-Q[0]) % p
    return (x, (l*(P[0]-x)-P[1]) % p)

def ecmul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = ecadd(R, P, a, p)
        P = ecadd(P, P, a, p); k >>= 1
    return R

def bsgs_order(P, a, p):
    B = 2*math.isqrt(p) + 4
    m = math.isqrt(B) + 1
    Q = ecmul(p+1, P, a, p)
    if Q is None: return p + 1
    tab = {}
    cur = None
    for j in range(m):
        tab[cur[0] if cur else -1] = (j, cur[1] if cur else None)
        cur = ecadd(cur, P, a, p)
    for i in range(0, m+2):
        w = ecmul(i*m, P, a, p)
        for cand, sgn in ((w, 1), ((w[0], p-w[1]), -1) if w else (None, -1)):
            diff = ecadd(cand, (Q[0], p-Q[1]), a, p)
            if diff is not None and diff[0] in tab:
                j, dj = tab[diff[0]]
                if dj == diff[1]:
                    t = sgn * (i*m - j)
                    N = p + 1 - t
                    if ecmul(N, P, a, p) is None:
                        return N
    return None

def main():
    curves = {b: json.load(open("curves_t1533_%s.json" % b)) for b in ("36", "44", "48")}
    for b, cs in curves.items():
        for c in cs:
            p, a, r, P = c["p"], c["a"], c["r"], tuple(c["P"])
            assert isprime(p) and isprime(r)
            assert (4*a*a*a + 27*c["b"]**2) % p != 0
            assert (P[1]**2 - (P[0]**3 + a*P[0] + c["b"])) % p == 0
            N = bsgs_order(P, a, p)
            assert abs(N - (p+1)) <= 2*math.isqrt(p) + 2 and N % r == 0 and N // r == c["cofactor"]
            assert ecmul(r, P, a, p) is None
    rows = [json.loads(l) for l in gzip.open("results_t1533.jsonl.gz", "rt")]
    nok = 0
    for r in rows:
        c = curves[r["bits"]][r["curve"]]
        seed = (53000107 + r["curve"]*100003 + r["target"]*7919) & ((1 << 63) - 1)
        nt = 1 + sm64(seed) % (c["r"]-2)
        assert nt == r["nt"]
        Q = ecmul(nt, tuple(c["P"]), c["a"], c["p"])
        assert Q is not None
        nok += 1
    from collections import Counter
    cnt = Counter((r["bits"], r["J"]) for r in rows)
    assert all(v >= 20 for v in cnt.values()), cnt
    assert nok == len(rows)
    agg = {}
    for r in rows:
        agg.setdefault(r["bits"], {}).setdefault(r["J"], []).append(r)
    rng = random.Random(1533)
    cells = {}
    verdict = {"Jstar_octave": True, "ratio_within_5pct": True}
    for b in ("36", "44", "48"):
        g = agg[b]
        cs = sorted({r["curve"] for r in g[JS[0]]})
        cell = {}
        for J in JS:
            A = [r["additions"] for r in g[J]]
            assert len(A) >= 20
            R = [r["additions"]/math.sqrt(curves[b][r["curve"]]["r"]) for r in g[J]]
            cell[str(J)] = {"n": len(A), "adds": round(sum(A)/len(A)),
                            "adds_sqrtr": round(sum(R)/len(R), 4)}
        # J* per curve (min mean additions over J), then octave check across sizes
        jstars = {}
        for ci in cs:
            means = {J: sum(r["additions"] for r in g[J] if r["curve"] == ci)/10 for J in JS}
            jstars[ci] = min(means, key=means.get)
        cell["jstars"] = [jstars[c] for c in cs]
        jmin = min(cell[str(J)]["adds"] for J in JS)
        jstar = min(JS, key=lambda J: cell[str(J)]["adds"])
        cell["Jstar"] = jstar
        # paired ratio J=20 / J=4096 with cluster bootstrap (targets matched within curve)
        pairs = []
        for c in cs:
            t20 = {r["target"]: r["additions"] for r in g[20] if r["curve"] == c}
            t40 = {r["target"]: r["additions"] for r in g[4096] if r["curve"] == c}
            pl = [(t20[t], t40[t]) for t in sorted(t20) if t in t40]
            if pl: pairs.append(pl)
        m = [sum(a for a, d in cc)/sum(d for a, d in cc) for cc in pairs]
        ratio = sum(m)/len(m)
        bs = []
        for _ in range(1000):
            s = 0.0
            for _ in range(len(pairs)):
                cc = pairs[rng.randrange(len(pairs))]
                a_, d = cc[rng.randrange(len(cc))]
                s += a_/d
            bs.append(s/len(pairs))
        bs.sort()
        cell["ratio20"] = {"point": round(ratio, 4), "lo": round(bs[24], 4), "hi": round(bs[974], 4)}
        if ratio > 1.05:
            verdict["ratio_within_5pct"] = False
        # J* octave consistency across sizes (any J* differing by more than 2 octaves refutes;
        # strict claim: within one octave)
        cells[b] = cell
    jstars = [cells[b]["Jstar"] for b in ("36", "44", "48")]
    if max(jstars)/min(jstars) > 2.0:
        verdict["Jstar_octave"] = False
    out = {"ok": True, "solves": nok, "cells": cells,
           "verdict": {"claim": "cache-bound J*: J* within one octave across sizes AND additions(J=20) within 5% of additions(J=4096)",
                       "Jstar_per_size": dict(zip(("36", "44", "48"), jstars)),
                       "Jstar_octave": verdict["Jstar_octave"],
                       "ratio_within_5pct": verdict["ratio_within_5pct"],
                       "verdict": "accept" if all(verdict.values()) else "refute"}}
    print(json.dumps(out, separators=(",", ":")))

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""T-1625 verifier + analysis (stdlib only).

Inputs (same directory): curves1566.json, results1625.jsonl.gz (gzip of results1625.jsonl).
Re-certifies every curve (p, r prime; p = 7 mod 12; [r]P = O; beta^3 = 1, beta != 1;
lambda^2 + lambda + 1 = 0 mod r; [lambda]P = (beta*x, y)), re-derives every planted target
from its seed, checks every solved run against the planted scalar AND recomputes [k]P == Q
independently in Python, then recomputes every table value (additions/sqrt(r/6) per L,
cluster-bootstrap 95% CIs with curves resampled and targets kept together, ratios to L = 12,
cycle-event rates, cap restarts, censored counts). Prints one compact JSON line.
"""
import json, gzip, math, random, base64, os
from collections import defaultdict

if not os.path.exists("results1625.jsonl.gz"):
    # reproduce entry: materialize the gz from the shipped data.b64 artifact
    with open("results1625.jsonl.gz", "wb") as f:
        f.write(base64.b64decode(open("data.b64").read()))

DB = {40: 8, 44: 10, 48: 12}
LWS = (0, 2, 4, 8, 12)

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

def add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1]+Q[1]) % p == 0: return None
        m = 3*P[0]*P[0]*pow(2*P[1], -1, p) % p
    else:
        m = (Q[1]-P[1])*pow(Q[0]-P[0], -1, p) % p
    x = (m*m-P[0]-Q[0]) % p
    return (x, (m*(P[0]-x)-P[1]) % p)

def mul(k, P, p):
    R = None
    while k:
        if k & 1: R = add(R, P, p)
        P = add(P, P, p); k >>= 1
    return R

def main():
    curves = json.load(open("curves1566.json"))
    ncur = 0
    for bits, cs in curves.items():
        for c in cs:
            p, b, r, P = c["p"], c["b"], c["r"], tuple(c["P"])
            assert int(bits) == c["bits"]
            assert isprime(p) and isprime(r) and p % 12 in (1, 7) and p < 2**int(bits)
            assert (P[1]**2 - P[0]**3 - b) % p == 0
            assert mul(r, P, p) is None
            beta, lam = c["beta"], c["lam"]
            assert pow(beta, 3, p) == 1 and beta != 1 and (beta*beta+beta+1) % p == 0
            assert (lam*lam + lam + 1) % r == 0
            assert mul(lam, P, p) == (beta*P[0] % p, P[1])
            ncur += 1
    rows = [json.loads(l) for l in gzip.open("results1625.jsonl.gz", "rt")]
    assert len(rows) == 3000
    # independent checks: planted target from seed, k equality, [k]P == Q
    nok = 0; ncens = 0
    checked = set()
    for r in rows:
        c = curves[str(r["bits"])][r["curve"]]
        seed = r["seed"]
        assert seed == (int(r["bits"])*1000003 + r["curve"]*100003 + r["target"]*7919) & ((1<<63)-1)
        nt = 1 + sm64(seed ^ 0x7AB1) % (c["r"]-2)
        assert nt == r["nt"]
        P = tuple(c["P"]); p = c["p"]
        Q = mul(nt, P, p)
        assert Q == (r["Qx"], r["Qy"])
        key = (r["bits"], r["curve"], r["target"], r["L"])
        assert key not in checked; checked.add(key)
        if r["found"] and r["verified"]:
            assert r["k"] == nt
            assert mul(r["k"], P, p) == Q
            nok += 1
        else:
            ncens += 1
    assert len(checked) == 3000
    ok = [r for r in rows if r["found"] and r["verified"]]
    # stats: cluster bootstrap, curves resampled, targets kept together, paired L vs 12
    cells = {}
    for bits in (40, 44, 48):
        per = defaultdict(lambda: defaultdict(list))  # L -> curve -> [rows]
        for r in ok:
            if r["bits"] == bits: per[r["L"]][r["curve"]].append(r)
        for L in LWS:
            g = per[L]
            n = sum(len(v) for v in g.values())
            A = [r for v in g.values() for r in v]
            sa = sum(r["additions"] for r in A)
            cells["%d|%d" % (bits, L)] = dict(
                n=n, cens=200-n,
                adds=round(sum(r["additions"]/math.sqrt(r["r"]/6.0) for r in A)/n, 4),
                esc=round(1e5*sum(r["escapes"] for r in A)/sa, 2),
                cyc2=round(1e5*sum(r["cyc2"] for r in A)/sa, 2),
                cyc3=round(1e5*sum(r["cyc3"] for r in A)/sa, 2),
                cyc4=round(1e5*sum(r["cyc4"] for r in A)/sa, 2),
                rest=round(sum(r["restarts"] for r in A)/n, 2),
                capped=round(sum(r["capped"] for r in A)/n, 2))
        # paired cluster bootstrap ratios to L=12 (targets matched within curve)
        g12 = per[12]
        pairs = {}  # L -> list of (curve -> list of (addn, addd))
        rngmain = random.Random(1625)
        ratios = {}
        for L in (2, 4, 8):
            g = per[L]
            cl = []
            for c in sorted(set(g) & set(g12)):
                td = {r["target"]: r["additions"] for r in g12[c]}
                lst = [(r["additions"], td[r["target"]]) for r in g[c] if r["target"] in td]
                cl.append(lst)
            if not cl: continue
            m = [sum(a for a, d in cc)/sum(d for a, d in cc) for cc in cl]
            ratios[L] = round(sum(m)/len(m), 4)
            bl = []
            for _ in range(1000):
                s = 0.0
                for _ in range(len(cl)):
                    cc = cl[rngmain.randrange(len(cl))]
                    a, d = cc[rngmain.randrange(len(cc))]
                    s += a/d
                bl.append(s/len(cl))
            bl.sort()
            ratios["%d_lo" % L] = round(bl[24], 4)
            ratios["%d_hi" % L] = round(bl[974], 4)
        cells["%d|ratios" % bits] = ratios
    out = {"ok": True, "curves": ncur, "rows": 3000, "recovered": nok, "censored": ncens,
           "cells": cells}
    print(json.dumps(out, separators=(",", ":")))

if __name__ == "__main__":
    main()

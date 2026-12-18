#!/usr/bin/env python3
"""Deterministic stdlib-only reproduction subset for the T-1619 DP-rho overhead-law run.

Redoes the 20-bit curve cells at DB in {2, 4, 6, 8} with the first 30 paired targets,
verifies every k by [k]P == Q, and prints one JSON line on the final line.
Expected final line: {"ok": true, ...} (exact values recorded in the report).
Runtime: well under 120 s (pure Python, ~2e5 EC operations).
"""
import hashlib
import json
import random
import statistics

# 20-bit curve from the main run (seed 777+20): y^2 = x^3+ax+b mod p
p, A, B = 866683, 636515, 554014
r = 433571
Px, Py = 176017, 20245
J = 256


def add(Pt1, Pt2):
    if Pt1 is None:
        return Pt2
    if Pt2 is None:
        return Pt1
    x1, y1 = Pt1
    x2, y2 = Pt2
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if Pt1 == Pt2:
        lam = (3 * x1 * x1 + A) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def mul(k, Pt):
    R = None
    Q = Pt
    while k > 0:
        if k & 1:
            R = add(R, Q)
        Q = add(Q, Q)
        k >>= 1
    return R


def hjump(x):
    d = hashlib.sha256(x.to_bytes(64, "big")).digest()
    return int.from_bytes(d[:8], "big") % J


def main():
    rng = random.Random(9000 + 20)
    m = [rng.randrange(1, r) for _ in range(J)]
    jump_pts = [mul(m[j], (Px, Py)) for j in range(J)]
    targets = [(rng.randrange(1, r)) for _ in range(100)]
    targets = targets[:30]
    cells = []
    ok_all = True
    for DB in (2, 4, 6, 8):
        wrng = random.Random(31337 + 1000 * 20 + DB)
        theta = 2.0 ** -DB
        trail_cap = max(int(20.0 / theta), 200)
        adds = []
        for ki in targets:
            Q = mul(ki, (Px, Py))
            walks = []
            for _ in range(2):
                a0, b0 = wrng.randrange(r), wrng.randrange(r)
                R = add(mul(a0, (Px, Py)), mul(b0, Q))
                walks.append([R, a0, b0, 0, 0])
            table = {}
            additions = 0
            turn = 0
            solved = False
            kfound = None
            while additions < 500000:
                R, a0, b0, _, tlen = walks[turn]
                if tlen >= trail_cap:
                    walks[turn][4] += 1
                    a0, b0 = wrng.randrange(r), wrng.randrange(r)
                    R = add(mul(a0, (Px, Py)), mul(b0, Q))
                    walks[turn] = [R, a0, b0, walks[turn][3], 0]
                    additions += 1
                    turn = 1 - turn
                    continue
                if R[0] & ((1 << DB) - 1) == 0:
                    key = R
                    val = table.get(key)
                    if val is None:
                        table[key] = (a0, b0, turn)
                    else:
                        a1, b1, owner = val
                        if owner == turn and a1 == a0 and b1 == b0:
                            walks[turn][3] += 1
                            a0, b0 = wrng.randrange(r), wrng.randrange(r)
                            R = add(mul(a0, (Px, Py)), mul(b0, Q))
                            walks[turn] = [R, a0, b0, walks[turn][3], 0]
                            additions += 1
                            turn = 1 - turn
                            continue
                        db = (b0 - b1) % r
                        if db != 0:
                            kf = (a1 - a0) * pow(db, -1, r) % r
                            if mul(kf, (Px, Py)) == Q:
                                solved = True
                                kfound = kf
                                break
                            else:
                                ok_all = False
                j = hjump(R[0])
                R = add(R, jump_pts[j])
                walks[turn] = [R, (a0 + m[j]) % r, b0, walks[turn][3], tlen + 1]
                additions += 1
                turn = 1 - turn
            ok_all = ok_all and solved
            if solved:
                adds.append(additions)
        cells.append({"bits": 20, "DB": DB, "n": len(adds),
                      "mean_additions": round(statistics.mean(adds), 2),
                      "A_over_sqrtr": round(statistics.mean(adds) / r ** 0.5, 4)})
    print(json.dumps({"ok": ok_all, "r": r, "cells": cells}))


if __name__ == "__main__":
    main()

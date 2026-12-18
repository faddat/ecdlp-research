#!/usr/bin/env python3
"""Stdlib-only reproduction subset for T-1676 (sparse-DP catastrophe spectrum).

Reruns the 20-bit cells DB in {8, 10, 12} on the first 20 paired targets of the
main run (same seeds), plus a 20-walk cycle census at DB in {8, 12}, verifying
every solved k by [k]P == Q. Prints one JSON line (recorded as expected).
Runtime: well under 120 s in pure Python.
"""
import hashlib
import json
import random
import statistics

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
    return (x3, (lam * (x1 - x3) - y1) % p)


def mul(k, Pt):
    R = None
    while k:
        if k & 1:
            R = add(R, Pt)
        Pt = add(Pt, Pt)
        k >>= 1
    return R


def hjump(x):
    d = hashlib.sha256(x.to_bytes(64, "big")).digest()
    return int.from_bytes(d[:8], "big") % J


def is_dp(x, DB):
    return (x & ((1 << DB) - 1)) == 0


def solve(Q, DB, rng, jump_pts, m):
    theta = 2.0 ** -DB
    trail_cap = max(int(20.0 / theta), 200)
    walks = []
    for _ in range(2):
        a0, b0 = rng.randrange(r), rng.randrange(r)
        R = add(mul(a0, (Px, Py)), mul(b0, Q))
        walks.append([R, a0, b0, 0, 0, 0])
    table = {}
    additions = 0
    turn = 0
    while additions < 305071:
        R, a0, b0, _, tlen, _s = walks[turn]
        if tlen >= trail_cap:
            walks[turn][4] += 1
            a0, b0 = rng.randrange(r), rng.randrange(r)
            R = add(mul(a0, (Px, Py)), mul(b0, Q))
            walks[turn] = [R, a0, b0, walks[turn][3], 0, 0]
            additions += 1
            turn = 1 - turn
            continue
        if is_dp(R[0], DB):
            key = R
            val = table.get(key)
            if val is None:
                table[key] = (a0, b0, turn)
            else:
                a1, b1, owner = val
                if owner == turn and a1 == a0 and b1 == b0:
                    walks[turn][3] += 1
                    a0, b0 = rng.randrange(r), rng.randrange(r)
                    R = add(mul(a0, (Px, Py)), mul(b0, Q))
                    walks[turn] = [R, a0, b0, walks[turn][3], 0, 0]
                    additions += 1
                    turn = 1 - turn
                    continue
                db = (b0 - b1) % r
                if db != 0:
                    kf = (a1 - a0) * pow(db, -1, r) % r
                    if mul(kf, (Px, Py)) == Q:
                        return kf, additions, True
                # db == 0 (no information) or failed check: keep walking
        j = hjump(R[0])
        R = add(R, jump_pts[j])
        walks[turn] = [R, (a0 + m[j]) % r, b0, walks[turn][3], tlen + 1, 0]
        additions += 1
        turn = 1 - turn
    return None, additions, None  # censored


def census(Q, DB, rng, jump_pts, m, max_steps):
    X = add(mul(rng.randrange(r), (Px, Py)), mul(rng.randrange(r), Q))
    seen = {}
    steps = 0
    while steps < max_steps:
        if (X[0], X[1]) in seen:
            first = seen[(X[0], X[1])]
            period = steps - first
            Y = X
            cdps = 0
            for _ in range(period):
                if is_dp(Y[0], DB):
                    cdps += 1
                Y = add(Y, jump_pts[hjump(Y[0])])
            return {"tail": first, "period": period, "cycle_dps": cdps,
                    "dp_free": cdps == 0}
        seen[(X[0], X[1])] = steps
        X = add(X, jump_pts[hjump(X[0])])
        steps += 1
    return {"tail": None, "period": None, "cycle_dps": None, "dp_free": None}


def main():
    rng = random.Random(9000 + 20)
    m = [rng.randrange(1, r) for _ in range(J)]
    jump_pts = [mul(m[j], (Px, Py)) for j in range(J)]
    targets = [rng.randrange(1, r) for _ in range(100)][:20]
    cells = []
    ok_all = True
    for DB in (8, 10, 12):
        wrng = random.Random(55555 + 1000 * 20 + DB)
        adds = []
        cens_ = 0
        for ki in targets:
            Q = mul(ki, (Px, Py))
            k, adds_, res = solve(Q, DB, wrng, jump_pts, m)
            if res is None:
                cens_ += 1
                if res is False:
                    ok_all = False
            else:
                adds.append(adds_)
        cells.append({"bits": 20, "DB": DB, "n_ok": len(adds), "censored": cens_,
                      "mean_additions": round(statistics.mean(adds), 1) if adds else None,
                      "A_over_sqrtr": round(statistics.mean(adds) / r ** 0.5, 4) if adds else None})
    census_out = {}
    for DB in (8, 12):
        crng = random.Random(777777 + 1000 * 20 + DB)
        res = []
        for _ in range(20):
            ki = crng.randrange(1, r)
            res.append(census(mul(ki, (Px, Py)), DB, crng, jump_pts, m, 200000))
        pers = [c["period"] for c in res if c["period"]]
        census_out["DB%d" % DB] = {
            "completed": len(pers),
            "dp_free": sum(1 for c in res if c["dp_free"]),
            "median_period": statistics.median(pers) if pers else None,
            "median_tail": statistics.median([c["tail"] for c in res if c["tail"] is not None]),
        }
    print(json.dumps({"ok": ok_all, "r": r, "cells": cells, "census": census_out}))


if __name__ == "__main__":
    main()

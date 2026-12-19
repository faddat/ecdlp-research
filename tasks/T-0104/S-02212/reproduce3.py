#!/usr/bin/env python3
"""Stdlib-only reproduction subset for T-0104 (class walk vs sparse DP).

Certified j=0 prime-order curve at 20 bits (constants from the main run, seed
4242+20; certification re-done inline: primality, on-curve, [r]P=O, CM relations).
Reruns the DB=6 class-walk cell (escape on and off) on the first 20 paired targets
and a 20-walk cycle census at DB=6 and DB=8. Prints one JSON line (recorded).
Runtime: well under 120 s.
"""
import hashlib
import json
import random
import statistics

p, A, B = 612439, 0, 197840
r = 153487
Px, Py = 58790, 269922
beta, lam = 32896, 90059
J = 256


def is7(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def add(P1, P2):
    if P1 is None:
        return P2
    if P2 is None:
        return P1
    x1, y1 = P1
    x2, y2 = P2
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P1 == P2:
        l = (3 * x1 * x1 + A) * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)


def mul(k, Pt):
    R = None
    while k:
        if k & 1:
            R = add(R, Pt)
        Pt = add(Pt, Pt)
        k >>= 1
    return R


def canon(x, y, a, b):
    x1 = x * beta % p
    x2 = x1 * beta % p
    bx, i = x, 0
    if x1 < bx:
        bx, i = x1, 1
    if x2 < bx:
        bx, i = x2, 2
    u = (1, lam, lam * lam % r)[i]
    if p - y < y:
        y = p - y
        u = (-u) % r
    return bx, y, a * u % r, b * u % r


def hjump(x):
    d = hashlib.sha256(x.to_bytes(64, "big")).digest()
    return int.from_bytes(d[:8], "big") % J


def is_dp(x, DB):
    return (x & ((1 << DB) - 1)) == 0


def fresh(rng, Q, restarts=0, cap_restarts=0):
    while True:
        a0, b0 = rng.randrange(r), rng.randrange(r)
        R = add(mul(a0, (Px, Py)), mul(b0, Q))
        if R is not None:
            break
    cx, cy, a0, b0 = canon(R[0], R[1], a0, b0)
    return [[cx, cy], a0, b0, restarts, 0, [], None, cap_restarts]


def solve(Q, DB, rng, jump_pts, m, cap, escape, LW=12):
    theta = 2.0 ** -DB
    trail_cap = max(int(20.0 / theta), 200)
    walks = [fresh(rng, Q), fresh(rng, Q)]
    table = {}
    additions = 0
    turn = 0
    while additions < cap:
        X, a0, b0, _, tlen, hist, ovr, cres = walks[turn]
        if tlen >= trail_cap:
            walks[turn] = fresh(rng, Q, walks[turn][3], cres + 1)
            additions += 1
            turn = 1 - turn
            continue
        j = ovr if ovr is not None else hjump(X[0])
        Y = add((X[0], X[1]), jump_pts[j])
        if Y is None:
            walks[turn][5] = []
            walks[turn][4] = 0
            additions += 1
            turn = 1 - turn
            continue
        cx, cy, na, nb = canon(Y[0], Y[1], (a0 + m[j]) % r, b0)
        hist = ([X[0]] + hist)[:12]
        walks[turn] = [[cx, cy], na, nb, walks[turn][3], tlen + 1, hist, None, cres]
        additions += 1
        if is_dp(cx, DB):
            key = (cx, cy)
            val = table.get(key)
            if val is None:
                table[key] = (na, nb, turn)
                walks[turn][5] = []
                walks[turn][4] = 0
            else:
                a1, b1, owner = val
                if owner == turn and a1 == na and b1 == nb:
                    walks[turn] = fresh(rng, Q, walks[turn][3] + 1, cres)
                    additions += 1
                    turn = 1 - turn
                    continue
                db = (nb - b1) % r
                if db != 0:
                    kf = (a1 - na) * pow(db, -1, r) % r
                    if mul(kf, (Px, Py)) == Q:
                        return kf, additions, True
        elif escape:
            kk = 0
            for idx in range(2, LW + 1):
                if idx <= len(hist) and hist[idx - 1] == cx:
                    kk = idx
                    break
            if kk:
                walks[turn][6] = (j + 1) % J
                walks[turn][5] = []
        turn = 1 - turn
    return None, additions, None


def census(Q, DB, rng, jump_pts, m, max_steps):
    while True:
        a0, b0 = rng.randrange(r), rng.randrange(r)
        R = add(mul(a0, (Px, Py)), mul(b0, Q))
        if R is not None:
            break
    cx, cy, _, _ = canon(R[0], R[1], a0, b0)
    seen = {}
    steps = 0
    while steps < max_steps:
        if (cx, cy) in seen:
            first = seen[(cx, cy)]
            period = steps - first
            sx, sy = cx, cy
            cdps = 0
            for _ in range(period):
                if is_dp(sx, DB):
                    cdps += 1
                Y = add((sx, sy), jump_pts[hjump(sx)])
                if Y is None:
                    return {"period": period, "inf": True}
                sx, sy, _, _ = canon(Y[0], Y[1], 1, 1)
            return {"tail": first, "period": period, "cycle_dps": cdps,
                    "dp_free": cdps == 0}
        seen[(cx, cy)] = steps
        Y = add((cx, cy), jump_pts[hjump(cx)])
        if Y is None:
            return {"inf": True}
        cx, cy, _, _ = canon(Y[0], Y[1], 1, 1)
        steps += 1
    return {"period": None}


def main():
    # inline certification
    cert = {"p": is7(p), "r": is7(r), "on_curve": (Py * Py - Px ** 3 - B) % p == 0,
            "rpO": mul(r, (Px, Py)) is None,
            "beta_ok": beta != 1 and beta ** 3 % p == 1,
            "lam_ok": (lam * lam + lam + 1) % r == 0,
            "cm": mul(lam, (Px, Py)) == (beta * Px % p, Py)}
    ok_all = all(cert.values())
    rng = random.Random(9000 + 20)
    m = [rng.randrange(1, r) for _ in range(J)]
    jump_pts = [mul(m[j], (Px, Py)) for j in range(J)]
    targets = [rng.randrange(1, r) for _ in range(100)][:20]
    cells = []
    sq = (r / 6.0) ** 0.5
    for DB in (6,):
        for escape in (True, False):
            wrng = random.Random(66666 + 1000 * 20 + DB + (7 if escape else 0))
            adds, cens = [], 0
            for ki in targets:
                Q = mul(ki, (Px, Py))
                k, adds_, res = solve(Q, DB, wrng, jump_pts, m,
                                      max(int(300 * sq), 100000), escape)
                if res is None:
                    cens += 1
                elif res is False:
                    ok_all = False
                else:
                    adds.append(adds_)
            cells.append({"DB": DB, "escape": escape, "n_ok": len(adds),
                          "censored": cens,
                          "mean_additions": round(statistics.mean(adds), 1) if adds else None,
                          "A_over_sqrtr6": round(statistics.mean(adds) / sq, 3) if adds else None})
    census_out = {}
    for DB in (6, 8):
        crng = random.Random(888888 + 1000 * 20 + DB + 7)
        res = []
        for _ in range(20):
            ki = crng.randrange(1, r)
            res.append(census(mul(ki, (Px, Py)), DB, crng, jump_pts, m, 200000))
        pers = [c["period"] for c in res if c.get("period")]
        census_out["DB%d" % DB] = {"completed": len(pers),
                                   "periods": sorted(set(pers)),
                                   "dp_free": sum(1 for c in res if c.get("dp_free"))}
    print(json.dumps({"ok": ok_all, "cert": cert, "r": r,
                      "cells": cells, "census": census_out}))


if __name__ == "__main__":
    main()

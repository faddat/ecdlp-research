#!/usr/bin/env python3
"""T-0104: does the order-6 class walk avoid the sparse-DP catastrophe?

Certified j=0 prime-order curves (p = 1 mod 3, y^2 = x^3 + b). Class walk:
canonical representative = smallest of {x, beta x, beta^2 x} with y <= p - y;
scalars (a,b) tracked through the class map via u in {1, lambda, lambda^2} and
sign flip via -u. Two walkers, J = 256 shared P-multiple jump table, DP on
canonical x, deterministic escape index+1 on lag 2..12 class repeats,
trail cap 20/theta, global cap 300*sqrt(r/6). Census of the class-walk map.
Control arm: escape=False (no lag detection, trail cap only).
"""
import json
import math
import random
import statistics
import time

from curve_gen import Pt, ec_add, ec_mul, count_points, hash_jump
import sympy

J = 256
CAPF = 300
SIZES = [20, 24]
DB_GRID = {20: [6, 8, 10], 24: [6, 8, 10]}
N = 100


def find_j0_curve(bits, seed):
    rng = random.Random(seed)
    while True:
        p = sympy.nextprime(rng.getrandbits(bits) | (1 << (bits - 1)))
        if p % 4 != 3 or p % 3 != 1:
            continue
        g = rng.randrange(2, int(p))
        beta = pow(g, (p - 1) // 3, p)
        if beta == 1:
            continue
        b = rng.randrange(1, int(p))
        n = count_points(p, 0, b)
        fac = sympy.factorint(n)
        q = max([f for f in fac if sympy.isprime(f) and f > (1 << (bits - 3))] or [0])
        if not q or q % 3 != 1:
            continue
        h = n // q
        if h == 0:
            continue
        lam = None
        for gq in range(2, 300):
            lq = pow(gq, (q - 1) // 3, q)
            if lq != 1 and (lq * lq + lq + 1) % q == 0:
                lam = lq
                break
        if lam is None:
            continue
        for _ in range(300):
            x = rng.randrange(0, int(p))
            rhs = (x * x % p * x + b) % p
            if pow(rhs, (p - 1) // 2, p) not in (1, 0):
                continue
            y = pow(rhs, (p + 1) // 4, p)
            if (y * y - rhs) % p != 0:
                continue
            R = Pt(x, y)
            P = ec_mul(h, R, p, 0)
            if P.inf:
                continue
            L = ec_mul(lam, P, p, 0)
            if L.inf or (L.x != beta * P.x % p) or (L.y != P.y):
                continue
            if not ec_mul(q, P, p, 0).inf:
                continue
            return int(p), int(b), int(q), P, int(beta), int(lam), n


def canon(x, y, a, b, p, r, beta, lam):
    if x is None:
        return None, None, a, b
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


def is_dp(x, DB):
    return (x & ((1 << DB) - 1)) == 0


def fresh(rng, p, r, P, Q, beta, lam, restarts=0, cap_restarts=0):
    while True:
        a0, b0 = rng.randrange(r), rng.randrange(r)
        R = ec_add(ec_mul(a0, P, p, 0), ec_mul(b0, Q, p, 0), p, 0)
        if not R.inf:
            break
    cx, cy, a0, b0 = canon(R.x, R.y, a0, b0, p, r, beta, lam)
    # slots: [X, a, b, self_restarts, tlen, hist, ovr, cap_restarts]
    return [[cx, cy], a0, b0, restarts, 0, [], None, cap_restarts]


def run_solve(p, b, r, P, Q, beta, lam, DB, rng, jump_pts, m, cap, escape, LW=12):
    theta = 2.0 ** -DB
    trail_cap = max(int(20.0 / theta), 200)
    walks = [fresh(rng, p, r, P, Q, beta, lam), fresh(rng, p, r, P, Q, beta, lam)]
    table = {}
    additions = 0
    escapes = 0
    useless = 0
    turn = 0
    while additions < cap:
        X, a0, b0, _, tlen, hist, ovr, cres = walks[turn]
        if tlen >= trail_cap:
            walks[turn] = fresh(rng, p, r, P, Q, beta, lam,
                                walks[turn][3], cres + 1)
            additions += 1
            turn = 1 - turn
            continue
        j = ovr if ovr is not None else hash_jump(X[0], J)
        Y = ec_add(Pt(X[0], X[1]), jump_pts[j], p, 0)
        if Y.inf:
            walks[turn][5] = []
            walks[turn][4] = 0
            additions += 1
            turn = 1 - turn
            continue
        cx, cy, na, nb = canon(Y.x, Y.y, (a0 + m[j]) % r, b0, p, r, beta, lam)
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
                    walks[turn] = fresh(rng, p, r, P, Q, beta, lam,
                                        walks[turn][3] + 1, walks[turn][7])
                    additions += 1
                    turn = 1 - turn
                    continue
                db = (nb - b1) % r
                if db == 0:
                    useless += 1
                else:
                    k = (a1 - na) * pow(db, -1, r) % r
                    return {"k": k, "additions": additions, "escapes": escapes,
                            "cap_restarts": walks[0][7] + walks[1][7],
                            "self_restarts": walks[0][3] + walks[1][3],
                            "table": len(table),
                            "verified": ec_mul(k, P, p, 0).x == Q.x}
        elif escape:
            kk = 0
            for idx in range(2, LW + 1):
                if idx <= len(hist) and hist[idx - 1] == cx:
                    kk = idx
                    break
            if kk:
                escapes += 1
                walks[turn][6] = (j + 1) % J
                walks[turn][5] = []
        turn = 1 - turn
    return {"censored": True, "additions": additions, "escapes": escapes,
            "cap_restarts": walks[0][7] + walks[1][7],
            "self_restarts": walks[0][3] + walks[1][3], "table": len(table)}


def census(p, b, r, P, Q, beta, lam, DB, rng, jump_pts, m, max_steps):
    while True:
        a0, b0 = rng.randrange(r), rng.randrange(r)
        R = ec_add(ec_mul(a0, P, p, 0), ec_mul(b0, Q, p, 0), p, 0)
        if not R.inf:
            break
    cx, cy, _, _ = canon(R.x, R.y, a0, b0, p, r, beta, lam)
    seen = {}
    steps = 0
    while steps < max_steps:
        if (cx, cy) in seen:
            first = seen[(cx, cy)]
            period = steps - first
            # count DPs on the cycle: replay the canonical map for one period
            sx, sy = cx, cy
            cdps = 0
            for _ in range(period):
                if is_dp(sx, DB):
                    cdps += 1
                j = hash_jump(sx, J)
                Xn = ec_add(Pt(sx, sy), jump_pts[j], p, 0)
                if Xn.inf:
                    return {"tail": first, "period": period, "cycle_dps": None,
                            "dp_free": None, "inf_on_cycle": True}
                sx, sy, _, _ = canon(Xn.x, Xn.y, 1, 1, p, r, beta, lam)
            return {"tail": first, "period": period, "cycle_dps": cdps,
                    "dp_free": cdps == 0}
        seen[(cx, cy)] = steps
        j = hash_jump(cx, J)
        X = ec_add(Pt(cx, cy), jump_pts[j], p, 0)
        if X.inf:
            return {"tail": None, "period": None, "cycle_dps": None,
                    "dp_free": None, "inf_on_cycle": True}
        cx, cy, _, _ = canon(X.x, X.y, 1, 1, p, r, beta, lam)
        steps += 1
    return {"tail": None, "period": None, "cycle_dps": None, "dp_free": None}


def main():
    out = {"cells": [], "design": "order-6 class walk, J=256 shared P-multiple jump "
           "table, canonical class via beta^i x and y<=p-y, escape index+1 lag 2..12 "
           "(and control without escape), DP on canonical x low bits",
           "seed_base": 20261219}
    for bits in SIZES:
        p, b, r, P, beta, lam, nE = find_j0_curve(bits, 4242 + bits)
        rng = random.Random(9000 + bits)
        m = [rng.randrange(1, r) for _ in range(J)]
        jump_pts = [ec_mul(m[j], P, p, 0) for j in range(J)]
        targets = []
        for i in range(N):
            ki = rng.randrange(1, r)
            targets.append((ki, ec_mul(ki, P, p, 0)))
        cap = max(int(CAPF * math.sqrt(r / 6.0)), 100000)
        for DB in DB_GRID[bits]:
            for escape in (True, False):
                wrng = random.Random(66666 + 1000 * bits + DB + (7 if escape else 0))
                adds, ok, cens = [], 0, 0
                esc, capr = [], []
                t0 = time.time()
                for ki, Q in targets:
                    s = run_solve(p, b, r, P, Q, beta, lam, DB, wrng, jump_pts, m,
                                  cap, escape)
                    if s.get("censored"):
                        cens += 1
                    else:
                        assert s["verified"], "VERIFICATION FAILED"
                        ok += 1
                        adds.append(s["additions"])
                        esc.append(s["escapes"])
                        capr.append(s["cap_restarts"])
                sq = math.sqrt(r / 6.0)
                mean_a = statistics.mean(adds) if adds else None
                crng = random.Random(888888 + 1000 * bits + DB + (7 if escape else 0))
                cen = []
                for _ in range(20):
                    ki = crng.randrange(1, r)
                    cen.append(census(p, b, r, P, ec_mul(ki, P, p, 0), beta, lam, DB,
                                      crng, jump_pts, m,
                                      4 * max(int(20.0 / 2.0 ** -DB), 200)))
                pers = [c["period"] for c in cen if c["period"]]
                cell = {"bits": bits, "p": p, "b": b, "r": r, "beta": beta,
                        "lambda": lam, "DB": DB, "escape": escape,
                        "t": 2.0 ** -DB * sq, "n_ok": ok, "censored": cens,
                        "mean_additions": mean_a,
                        "A_over_sqrtr6": mean_a / sq if mean_a else None,
                        "mean_escapes": statistics.mean(esc) if esc else None,
                        "mean_cap_restarts": statistics.mean(capr) if capr else None,
                        "census": {"completed": len(pers),
                                   "median_period": statistics.median(pers) if pers else None,
                                   "periods": sorted(set(pers))[:8],
                                   "dp_free_fraction": sum(1 for c in cen if c["dp_free"]) / max(1, len(cen))},
                        "secs": round(time.time() - t0, 1)}
                out["cells"].append(cell)
                print(json.dumps(cell), flush=True)
                with open("results3_raw.json", "w") as f:
                    json.dump(out, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()

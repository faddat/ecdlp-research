#!/usr/bin/env python3
"""T-1619 overhead-law calibration: plain DP rho (no negation map, J=256 hash-index jumps).

Standard two-walker DP rho: shared jump table jump_pts[j] = m[j]*P with random m[j]
(fixed per curve, reused across targets and DB, as a real solver would); per solve two
walkers R_i = a_i*P + b_i*Q with independent random starts, jump adds m[j] to a_i only.
Collision of two DP states with distinct (a,b) solves k = (a1-a0)/(b0-b1) mod r.
Additions = total walker steps (precomputation of J jump points reported separately).

Hypothesis under test: A/sqrt(r) = c0 * (1 + alpha * theta*sqrt(r)), theta = 2^-DB.
"""
import hashlib
import json
import random
import statistics
import time

from curve_gen import Pt, ec_add, ec_mul, find_prime_order_curve, is_dp


def hash_jump(x, J=256):
    d = hashlib.sha256(int(x).to_bytes(64, "big")).digest()
    return int.from_bytes(d[:8], "big") % J


J = 256
GRID = [20, 24, 28]
DB_GRID = [2, 4, 6, 8, 10, 12]
N = 100
CAP_FACTOR = 50.0


def run_solve(p, a, b, r, P, Q, DB, rng, jump_pts, m, cap):
    theta = 2.0 ** -DB
    trail_cap = max(int(20.0 / theta), 200)  # abandon DP-free/looping trails
    walks = []
    for _ in range(2):
        a0, b0 = rng.randrange(r), rng.randrange(r)
        R = ec_add(ec_mul(a0, P, p, a), ec_mul(b0, Q, p, a), p, a)
        walks.append([R, a0, b0, 0, 0])  # point, a, b, restarts, trail-restarts
    table = {}
    additions = 0
    useless = 0
    turn = 0
    while additions < cap:
        R, a0, b0, _, tlen = walks[turn]
        if tlen >= trail_cap:
            # trail cap: restart walker from a fresh random point
            walks[turn][4] += 1
            a0, b0 = rng.randrange(r), rng.randrange(r)
            R = ec_add(ec_mul(a0, P, p, a), ec_mul(b0, Q, p, a), p, a)
            walks[turn] = [R, a0, b0, walks[turn][3], 0]
            additions += 1
            turn = 1 - turn
            continue
        if is_dp(R.x, DB):
            key = (R.x, R.y)
            val = table.get(key)
            if val is None:
                table[key] = (a0, b0, turn)
            else:
                a1, b1, owner = val
                if owner == turn and a1 == a0 and b1 == b0:
                    # exact self-revisit: walker stuck in a jump cycle -> restart it
                    walks[turn][3] += 1
                    a0, b0 = rng.randrange(r), rng.randrange(r)
                    R = ec_add(ec_mul(a0, P, p, a), ec_mul(b0, Q, p, a), p, a)
                    walks[turn] = [R, a0, b0, walks[turn][3], 0]
                    additions += 1
                    turn = 1 - turn
                    continue
                db = (b0 - b1) % r
                if db == 0:
                    useless += 1  # same b: no information, keep walking
                else:
                    k = (a1 - a0) * pow(db, -1, r) % r
                    return {"k": k, "additions": additions, "table": len(table),
                            "restarts": walks[0][3] + walks[1][3],
                            "trail_restarts": walks[0][4] + walks[1][4],
                            "useless": useless,
                            "verified": ec_mul(k, P, p, a).x == Q.x}
        j = hash_jump(R.x, J)
        R = ec_add(R, jump_pts[j], p, a)
        walks[turn] = [R, (a0 + m[j]) % r, b0, walks[turn][3], tlen + 1]
        additions += 1
        turn = 1 - turn
    return {"censored": True, "additions": additions, "table": len(table),
            "restarts": walks[0][3] + walks[1][3],
            "trail_restarts": walks[0][4] + walks[1][4], "useless": useless}


def main():
    out = {"grid": GRID, "db_grid": DB_GRID, "N": N, "seed_base": 20261219,
           "design": "plain DP rho, 2 walkers, J=256 P-multiple jump table, "
                     "hash(x) sha256-truncated mod J, DP iff x & (2^DB-1)==0",
           "cells": []}
    for bits in GRID:
        p, a, b, r, P, nE, tries = find_prime_order_curve(bits, 777 + bits)
        rng = random.Random(9000 + bits)
        m = [rng.randrange(1, r) for _ in range(J)]
        jump_pts = [ec_mul(m[j], P, p, a) for j in range(J)]
        targets = []
        for i in range(N):
            ki = rng.randrange(1, r)
            targets.append((ki, ec_mul(ki, P, p, a)))
        cap = max(int(300 * r ** 0.5), 100000)
        for DB in DB_GRID:
            wrng = random.Random(31337 + 1000 * bits + DB)
            adds, tabs, res, cens, usel, rest, trest = [], [], [], 0, 0, 0, 0
            t0 = time.time()
            for ki, Q in targets:
                s = run_solve(p, a, b, r, P, Q, DB, wrng, jump_pts, m, cap)
                if s.get("censored"):
                    cens += 1
                else:
                    assert s["verified"], "VERIFICATION FAILED"
                    adds.append(s["additions"])
                    tabs.append(s["table"])
                res.append(s)
                usel += s["useless"]
                rest += s["restarts"]
                trest += s.get("trail_restarts", 0)
            sq = r ** 0.5
            mean_a = statistics.mean(adds) if adds else None
            cell = {
                "bits": bits, "p": p, "a": a, "b": b, "r": r, "DB": DB,
                "theta": 2.0 ** -DB, "theta_sqrt_r": 2.0 ** -DB * sq,
                "n_ok": len(adds), "censored": cens,
                "mean_additions": mean_a,
                "A_over_sqrtr": mean_a / sq if mean_a else None,
                "mean_table": statistics.mean(tabs) if tabs else None,
                "useless_collisions": usel, "restarts": rest,
                "trail_restarts": trest,
                "secs": round(time.time() - t0, 1),
            }
            out["cells"].append(cell)
            print(json.dumps(cell), flush=True)
    with open("results_raw.json", "w") as f:
        json.dump(out, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()

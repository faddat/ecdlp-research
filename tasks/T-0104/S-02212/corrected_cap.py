#!/usr/bin/env python3
"""Correction run for S-02189: proper cap-restart counting for the S-02150 solver.

In experiment2.py the per-walker slot [4] held the trail length, so the reported
mean_cap_restarts actually summed current trail lengths at solve end. This rerun
adds a real cap-restart counter (slot 5) and reruns the sparse cells with the
identical seeds, solver design and targets. Additions, verification and census
logic are unchanged from S-02189.
"""
import json
import math
import random
import statistics
import time

from curve_gen import ec_add, ec_mul, find_prime_order_curve, hash_jump, is_dp

J = 256
CAPF = 300
GRID = [(20, [10, 11, 12]), (24, [10, 11, 12])]
N = 100


def run_solve(p, a, b, r, P, Q, DB, rng, jump_pts, m, cap):
    theta = 2.0 ** -DB
    trail_cap = max(int(20.0 / theta), 200)
    # slot: [X, a0, b0, self_restarts, trail_len, own_dps, steps, cap_restarts]
    walks = []
    for _ in range(2):
        a0, b0 = rng.randrange(r), rng.randrange(r)
        R = ec_add(ec_mul(a0, P, p, a), ec_mul(b0, Q, p, a), p, a)
        walks.append([R, a0, b0, 0, 0, {}, 0, 0])
    table = {}
    additions = 0
    useless = 0
    turn = 0
    while additions < cap:
        R, a0, b0, sres, tlen, own, steps, cres = walks[turn]
        if tlen >= trail_cap:
            walks[turn] = [None, 0, 0, sres, 0, own, 0, cres + 1]
            a0, b0 = rng.randrange(r), rng.randrange(r)
            R = ec_add(ec_mul(a0, P, p, a), ec_mul(b0, Q, p, a), p, a)
            walks[turn][0] = R
            walks[turn][1] = a0
            walks[turn][2] = b0
            additions += 1
            turn = 1 - turn
            continue
        if is_dp(R.x, DB):
            key = (R.x, R.y)
            val = table.get(key)
            if val is None:
                table[key] = (a0, b0, turn)
                if key not in own:
                    own[key] = steps
                walks[turn][4] = 0
                walks[turn][6] = 0
            else:
                a1, b1, owner = val
                if owner == turn and a1 == a0 and b1 == b0:
                    walks[turn] = [None, 0, 0, sres + 1, 0, own, 0, cres]
                    a0, b0 = rng.randrange(r), rng.randrange(r)
                    R = ec_add(ec_mul(a0, P, p, a), ec_mul(b0, Q, p, a), p, a)
                    walks[turn][0] = R
                    walks[turn][1] = a0
                    walks[turn][2] = b0
                    additions += 1
                    turn = 1 - turn
                    continue
                db = (b0 - b1) % r
                if db == 0:
                    useless += 1
                else:
                    k = (a1 - a0) * pow(db, -1, r) % r
                    return {"k": k, "additions": additions,
                            "cap_restarts": walks[0][7] + walks[1][7],
                            "self_restarts": walks[0][3] + walks[1][3],
                            "own_dps": len(walks[0][5]) + len(walks[1][5]),
                            "table": len(table),
                            "useless": useless,
                            "verified": ec_mul(k, P, p, a).x == Q.x}
        j = hash_jump(R.x, J)
        R = ec_add(R, jump_pts[j], p, a)
        walks[turn] = [R, (a0 + m[j]) % r, b0, sres, tlen + 1, own, steps + 1, cres]
        additions += 1
        turn = 1 - turn
    return {"censored": True, "additions": additions,
            "cap_restarts": walks[0][7] + walks[1][7],
            "self_restarts": walks[0][3] + walks[1][3],
            "table": len(table), "useless": useless}


def main():
    out = {"cells": [], "note": "corrected cap-restart accounting for S-02189; "
           "identical solver design, seeds and targets"}
    for bits, dbgrid in GRID:
        p, a, b, r, P, nE, tries = find_prime_order_curve(bits, 777 + bits)
        rng = random.Random(9000 + bits)
        m = [rng.randrange(1, r) for _ in range(J)]
        jump_pts = [ec_mul(m[j], P, p, a) for j in range(J)]
        targets = []
        for i in range(N):
            ki = rng.randrange(1, r)
            targets.append((ki, ec_mul(ki, P, p, a)))
        cap = max(int(CAPF * r ** 0.5), 100000)
        for DB in dbgrid:
            wrng = random.Random(55555 + 1000 * bits + DB)
            adds, ok, cens, capr, selfr = [], 0, 0, [], []
            t0 = time.time()
            for ki, Q in targets:
                s = run_solve(p, a, b, r, P, Q, DB, wrng, jump_pts, m, cap)
                if s.get("censored"):
                    cens += 1
                else:
                    assert s["verified"], "VERIFICATION FAILED"
                    ok += 1
                    adds.append(s["additions"])
                capr.append(s["cap_restarts"])
                selfr.append(s["self_restarts"])
            sq = r ** 0.5
            mean_a = statistics.mean(adds) if adds else None
            cell = {"bits": bits, "r": r, "DB": DB, "t": 2.0 ** -DB * sq,
                    "n_ok": ok, "censored": cens,
                    "mean_additions": mean_a,
                    "A_over_sqrtr": mean_a / sq if mean_a else None,
                    "mean_cap_restarts_all_runs": statistics.mean(capr),
                    "mean_cap_restarts_ok": statistics.mean(capr[:ok]) if ok else None,
                    "mean_self_restarts_all_runs": statistics.mean(selfr),
                    "secs": round(time.time() - t0, 1)}
            out["cells"].append(cell)
            print(json.dumps(cell), flush=True)
            with open("results_cap.json", "w") as f:
                json.dump(out, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()

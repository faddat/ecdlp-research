#!/usr/bin/env python3
"""T-1676: sparse-DP catastrophe spectrum for plain two-walker DP rho.

Same solver as S-02150 (J=256 P-multiple jump table, trail cap 20/theta min 200,
exact-self-revisit restart, global cap 300*sqrt(r)). New instrumentation:
- per-walker own-DP map: on revisiting an own earlier DP state, log the step gap
  (direct measured cycle period) and restart that walker;
- per-solve counts of cap restarts, self-revisit restarts, distinct own DPs.
Hypothesis under test: mean A/sqrt(r) ~ c/(1-exp(-t)), t = theta*sqrt(r).
"""
import json
import math
import random
import statistics
import time

from curve_gen import ec_add, ec_mul, find_prime_order_curve, hash_jump, is_dp

J = 256
CAPF = 300
SIZES = [20, 24]
# DB grids chosen so measured t = 2^-DB * sqrt(r) spans the target range
DB_GRID = {20: [8, 9, 10, 11, 12, 13, 14], 24: [6, 7, 8, 9, 10, 11, 12]}
N = 100


def run_solve(p, a, b, r, P, Q, DB, rng, jump_pts, m, cap):
    theta = 2.0 ** -DB
    trail_cap = max(int(20.0 / theta), 200)
    walks = []
    for _ in range(2):
        a0, b0 = rng.randrange(r), rng.randrange(r)
        R = ec_add(ec_mul(a0, P, p, a), ec_mul(b0, Q, p, a), p, a)
        walks.append([R, a0, b0, 0, 0, {}, 0])  # X,a,b,restarts,trail_restarts,ownDP,steps
    table = {}
    additions = 0
    cross_useless = 0
    turn = 0
    periods = []
    while additions < cap:
        R, a0, b0, _, tlen, own, steps = walks[turn]
        if tlen >= trail_cap:
            walks[turn][4] += 1
            a0, b0 = rng.randrange(r), rng.randrange(r)
            R = ec_add(ec_mul(a0, P, p, a), ec_mul(b0, Q, p, a), p, a)
            walks[turn] = [R, a0, b0, walks[turn][3], 0, {}, 0]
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
            else:
                a1, b1, owner = val
                if owner == turn and a1 == a0 and b1 == b0:
                    # own exact revisit: measured cycle period, then restart walker
                    if key in own:
                        periods.append(steps - own[key])
                    walks[turn][3] += 1
                    a0, b0 = rng.randrange(r), rng.randrange(r)
                    R = ec_add(ec_mul(a0, P, p, a), ec_mul(b0, Q, p, a), p, a)
                    walks[turn] = [R, a0, b0, walks[turn][3], 0, {}, 0]
                    additions += 1
                    turn = 1 - turn
                    continue
                db = (b0 - b1) % r
                if db == 0:
                    cross_useless += 1
                else:
                    k = (a1 - a0) * pow(db, -1, r) % r
                    return {"k": k, "additions": additions,
                            "cap_restarts": walks[0][4] + walks[1][4],
                            "self_restarts": walks[0][3] + walks[1][3],
                            "own_dps": len(walks[0][5]) + len(walks[1][5]),
                            "table": len(table),
                            "periods": periods[:200],
                            "useless": cross_useless,
                            "verified": ec_mul(k, P, p, a).x == Q.x}
        j = hash_jump(R.x, J)
        R = ec_add(R, jump_pts[j], p, a)
        walks[turn] = [R, (a0 + m[j]) % r, b0, walks[turn][3], tlen + 1, own, steps + 1]
        additions += 1
        turn = 1 - turn
    return {"censored": True, "additions": additions,
            "cap_restarts": walks[0][4] + walks[1][4],
            "self_restarts": walks[0][3] + walks[1][3],
            "own_dps": len(walks[0][5]) + len(walks[1][5]),
            "table": len(table), "periods": periods[:200],
            "useless": cross_useless}


def census(p, a, b, r, P, Q, DB, rng, jump_pts, m, max_steps):
    """Single walker, deterministic jump function, full state hash until first repeat.
    Returns tail length, cycle period, number of DPs on the cycle, DP-free bool."""
    X = ec_add(ec_mul(rng.randrange(r), P, p, a), ec_mul(rng.randrange(r), Q, p, a), p, a)
    seen = {}
    steps = 0
    dpm = (1 << DB) - 1
    cycle_dps = 0
    while steps < max_steps:
        if is_dp(X.x, DB):
            cycle_dps += 1
        if (X.x, X.y) in seen:
            first = seen[(X.x, X.y)]
            period = steps - first
            # recount DPs strictly on the cycle: walk one full period from current state
            Y = X
            cdps = 0
            for _ in range(period):
                if is_dp(Y.x, DB):
                    cdps += 1
                j = hash_jump(Y.x, J)
                Y = ec_add(Y, jump_pts[j], p, a)
            return {"tail": first, "period": period,
                    "cycle_dps": cdps, "dp_free": cdps == 0}
        seen[(X.x, X.y)] = steps
        j = hash_jump(X.x, J)
        X = ec_add(X, jump_pts[j], p, a)
        steps += 1
    return {"tail": None, "period": None, "cycle_dps": None, "dp_free": None}


def main():
    out = {"cells": [], "model": "A/sqrt(r) ~ c/(1-exp(-t)), t=theta*sqrt(r)",
           "seed_base": 20261219}
    for bits in SIZES:
        p, a, b, r, P, nE, tries = find_prime_order_curve(bits, 777 + bits)
        rng = random.Random(9000 + bits)
        m = [rng.randrange(1, r) for _ in range(J)]
        jump_pts = [ec_mul(m[j], P, p, a) for j in range(J)]
        targets = []
        for i in range(N):
            ki = rng.randrange(1, r)
            targets.append((ki, ec_mul(ki, P, p, a)))
        cap = max(int(CAPF * r ** 0.5), 100000)
        for DB in DB_GRID[bits]:
            wrng = random.Random(55555 + 1000 * bits + DB)
            adds, ok, cens = [], 0, 0
            capr, selfr, ownd, tabs, per = [], [], [], [], []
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
                    ownd.append(s["own_dps"])
                    tabs.append(s["table"])
                per.extend(s["periods"])
            sq = r ** 0.5
            mean_a = statistics.mean(adds) if adds else None
            # census: 20 independent single-walker cycle measurements
            crng = random.Random(777777 + 1000 * bits + DB)
            cens = []
            for _ in range(20):
                ki = crng.randrange(1, r)
                Qc = ec_mul(ki, P, p, a)
                cens.append(census(p, a, b, r, P, Qc, DB, crng, jump_pts, m,
                                   4 * max(int(20.0 / 2.0 ** -DB), 200)))
            tails = [c["tail"] for c in cens if c["tail"] is not None]
            pers = [c["period"] for c in cens if c["period"] is not None]
            cell = {"bits": bits, "p": p, "a": a, "b": b, "r": r, "DB": DB,
                    "theta": 2.0 ** -DB, "t": 2.0 ** -DB * sq,
                    "n_ok": ok, "censored": cens,
                    "mean_additions": mean_a,
                    "A_over_sqrtr": mean_a / sq if mean_a else None,
                    "mean_cap_restarts": statistics.mean(capr) if capr else None,
                    "mean_self_restarts": statistics.mean(selfr) if selfr else None,
                    "mean_own_dps": statistics.mean(ownd) if ownd else None,
                    "mean_table": statistics.mean(tabs) if tabs else None,
                    "median_period": statistics.median(per) if per else None,
                    "n_periods": len(per),
                    "mean_period": statistics.mean(per) if per else None,
                    "census": {"n": len(cens),
                               "completed": len(pers),
                               "median_tail": statistics.median(tails) if tails else None,
                               "median_period": statistics.median(pers) if pers else None,
                               "mean_period": statistics.mean(pers) if pers else None,
                               "dp_free_fraction": sum(1 for c in cens if c["dp_free"]) / max(1, len(cens)),
                               "mean_cycle_dps": statistics.mean([c["cycle_dps"] for c in cens if c["cycle_dps"] is not None]) if pers else None},
                    "secs": round(time.time() - t0, 1)}
            out["cells"].append(cell)
            print(json.dumps(cell), flush=True)
            with open("results2_raw.json", "w") as f:
                json.dump(out, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()

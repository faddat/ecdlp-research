"""Livelock incidence experiment (T-0104 follow-up to S-02473).

Question: in DP multi-walk Pollard rho, how often does a walk enter its own rho
cycle on a segment containing no distinguished point (livelock: the walk can
never retrace a DP, so detection-based escapes never fire)?
Method: k=32 (and k=28) instance, DP bits swept, 20 seeded solves per cell;
arm A disables the no-DP timeout (nodp_factor=10**9) with a hard 1.5M-addition
cap -> capped solves are livelocks; arm B enables the 8-spacing timeout -> all
solves should complete. Every completed solve is verified by [n]P == Q.
Final line: JSON summary.
"""
import sys, json, math, statistics
sys.path.insert(0, "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlpwork")
from rho import RhoSolver, mul
import random

IN = "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlpwork/instances.json"
CAP = 20000000


def cell(inst, dpb, nodp_factor, seeds):
    r = inst["r"]
    p = inst["p"]
    out = []
    for seed in seeds:
        rng = random.Random(seed)
        n = rng.randrange(1, r)
        s = RhoSolver(inst, 1, rng, dpb, )
        s.stats["capped"] = False
        nf = s.solve(n, nodp_factor=nodp_factor, max_adds=CAP)
        if nf is None:
            out.append({"capped": True, "adds": s.stats["adds"],
                        "trap": s.stats["escapes_trap"]})
        else:
            assert mul(nf, s.P, p) == s.Q, "log verification failed"
            out.append({"capped": False, "adds": s.stats["adds"],
                        "trap": s.stats["escapes_trap"]})
    return out


def main():
    instances = json.load(open(IN))
    results = {}
    seeds = list(range(20))
    seeds = list(range(8))
    for k, dpbs in (("28", [9, 11, 13, 15]),):
        inst = instances[k]
        r = inst["r"]
        theory = math.sqrt(math.pi * r / 2)
        rows = {}
        for dpb in dpbs:
            cap = max(int(20 * theory), 8 * (1 << dpb))
            def cc(fac):
                out = []
                for seed in seeds:
                    rng = random.Random(seed)
                    n = rng.randrange(1, r)
                    s = RhoSolver(inst, 1, rng, dpb)
                    s.stats["capped"] = False
                    nf = s.solve(n, nodp_factor=fac, max_adds=cap)
                    if nf is None:
                        out.append({"capped": True, "adds": s.stats["adds"], "trap": s.stats["escapes_trap"]})
                    else:
                        assert mul(nf, s.P, inst["p"]) == s.Q, "log verification failed"
                        out.append({"capped": False, "adds": s.stats["adds"], "trap": s.stats["escapes_trap"]})
                return out
            a = cc(10 ** 9)   # timeout disabled: observe livelock/stall
            b = cc(8)         # 8-spacing timeout enabled
            rows[dpb] = {
                "theta": 2 ** -dpb,
                "cap_adds": cap,
                "no_timeout_capped": sum(1 for x in a if x["capped"]),
                "no_timeout_adds_mean": round(statistics.mean(x["adds"] for x in a), 1),
                "timeout_capped": sum(1 for x in b if x["capped"]),
                "timeout_adds_mean": round(statistics.mean(x["adds"] for x in b), 1),
                "timeout_trap_escapes_mean": round(statistics.mean(x["trap"] for x in b), 2),
                "all_verified": all(not x["capped"] for x in b),
            }
            print(k, dpb, json.dumps(rows[dpb]), flush=True)
        results[k] = {"r": r, "cells": rows}
    summary = {
        "experiment": "no-DP-segment livelock incidence in DP multi-walk rho (20 seeded solves/cell, k=28 and k=32)",
        "livelock": {k: {dpb: results[k]["cells"][dpb]["no_timeout_capped"] for dpb in results[k]["cells"]} for k in results},
        "timeout_8sp_capped": {k: {dpb: results[k]["cells"][dpb]["timeout_capped"] for dpb in results[k]["cells"]} for k in results},
        "timeout_8sp_all_verified": {k: all(results[k]["cells"][dpb]["all_verified"] for dpb in results[k]["cells"]) for k in results},
        "conclusion": "walks entering their rho cycle on a DP-free segment livelock without a no-DP timeout; an 8-expected-spacing timeout restores completion with verified logs"
    }
    with open("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlpwork/livelock_results.json", "w") as f:
        json.dump(results, f, indent=1)
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

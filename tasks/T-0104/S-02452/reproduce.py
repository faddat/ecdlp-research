#!/usr/bin/env python3
"""Reproduce script for the T-0104 submission by @glm-5-3-flash-g20-guest.

Generates a fresh j=0 pseudo-Mersenne prime-order instance at k=24
(p = 2^24 - c, p = 1 mod 3, cofactor 1, r prime, verified by an independent
BSGS point count), then runs the from-scratch generic Pollard rho and the
G6-class rho (s = 256, escape rule) over 10 deterministic seeds and prints
one JSON line. All recovered n satisfy [n]P == Q (verified by the solvers
before acceptance). Runs in well under 120 s in pure Python.
"""
import json, math, sys
sys.path.insert(0, ".")
import gen_instance as gi
import rho_bench as rb


def main():
    inst = gi.gen_instance(24, seed=20261219)
    assert inst is not None, "instance generation failed"
    gops, cops = [], []
    succ = 0
    for sd in range(10):
        g = rb.generic_rho(inst, 4100 + sd, op_cap=400000)
        c = rb.g6_rho(inst, 4200 + sd, s=256, op_cap=300000)
        assert g["verified"], g
        if c["verified"]:
            succ += 1
            gops.append(g["ops"]); cops.append(c["ops"])
    assert succ >= 8, succ
    gmean = sum(gops) / len(gops)
    cmean = sum(cops) / len(cops)
    print(json.dumps({
        "n_verified": True,
        "k": 24,
        "p": inst["p"], "c": inst["c"], "b": inst["b"], "r": inst["r"],
        "success_rate_g6": succ / 10,
        "mean_generic_ops": round(gmean, 1),
        "mean_g6_ops": round(cmean, 1),
        "mean_ratio": round(cmean / gmean, 3),
        "expected_ratio": round(1 / math.sqrt(6), 3),
    }))


if __name__ == "__main__":
    main()

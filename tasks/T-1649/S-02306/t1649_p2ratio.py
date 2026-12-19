#!/usr/bin/env python3
"""
T-1649 R41.3: at matched J, is the negation-walk period-2 cycle rate exactly
3x the order-6 class-walk period-2 rate?

We measure the density of 2-cycles of the composite step map over uniformly
sampled classes: d2 = #{c : g(g(c)) = c} / samples, for
  negation walk (A=2): step X -> rep_pm1(X + M_j), j = idx(X)
  order-6 class walk (A=6): step X -> rep_pm3(X + M_j) with canonical
    min-x and min-y representative (G6 of S-02237 conventions).
Pure stdlib, deterministic seeds. Every reported number is from direct
group operations on one certified prime-order j=0 curve.
"""
import json
import math
import random
import importlib.util
import sys

_spec = importlib.util.spec_from_file_location(
    "t1732esc", "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/g06-work/t1732/t1732_escape.py")
_mod = importlib.util.module_from_spec(_spec)
sys.modules["t1732esc"] = _mod
_spec.loader.exec_module(_mod)
is_prime = _mod.is_prime
tonelli = _mod.tonelli
ec_add = _mod.ec_add
ec_mul = _mod.ec_mul
find_curve = _mod.find_curve


def mix64(z):
    z = (z * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return (z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF


def main():
    curve = find_curve(24)
    p, r, P = curve["p"], curve["r"], curve["P"]
    print("curve", p, 12, r)

    def rep2(X):   # negation walk: min-y representative
        return (X[0], min(X[1], p - X[1]))

    beta = next(pow(g, (p - 1) // 3, p) for g in range(2, 200)
                if pow(g, (p - 1) // 3, p) != 1)

    def rep6(X):   # order-6 walk: min-x, then min-y
        x, y = X
        x1 = (beta * x) % p
        x2 = (beta * x1) % p
        cx, cy = x, y
        if x1 < cx:
            cx, cy = x1, y
        if x2 < cx:
            cx, cy = x2, y
        return (cx, min(cy, p - cy))

    out = {"curve": {"p": p, "b": 12, "r": r}, "cells": {}}
    samples = 120000
    for J in (8, 16, 32, 64):
        rng = random.Random(1649 + J)
        M = []
        for _ in range(J):
            M.append(ec_mul(rng.randrange(1, r), P, p))
        res = {}
        for name, rep in (("negation_A2", rep2), ("order6_A6", rep6)):
            rng2 = random.Random(9917 + J)
            # pre-sample on-curve test classes
            pts = []
            while len(pts) < samples:
                x = rng2.randrange(p)
                y = tonelli((x * x * x + 12) % p, p)
                if y:
                    pts.append((x, y))
            cnt2 = 0
            for X in pts:
                X = rep(X)
                j = mix64((X[0] << 32) ^ X[1]) % J
                Y = rep(ec_add(X, M[j], p))
                j1 = mix64((Y[0] << 32) ^ Y[1]) % J
                Z = rep(ec_add(Y, M[j1], p))
                if Z == X:
                    cnt2 += 1
            res[name] = cnt2 / samples
        res["ratio"] = res["negation_A2"] / res["order6_A6"]
        res["negation_A2_times_J"] = res["negation_A2"] * J
        res["order6_A6_times_J"] = res["order6_A6"] * J
        out["cells"][f"J{J}"] = {k: round(v, 6) for k, v in res.items()}
        print(f"J={J}: negation d2*J={res['negation_A2_times_J']:.3f} "
              f"order6 d2*J={res['order6_A6_times_J']:.3f} ratio={res['ratio']:.3f}")

    ratios = [out["cells"][f"J{J}"]["ratio"] for J in (8, 16, 32, 64)]
    compact = {
        "ok": True,
        "ratios_J8_16_32_64": ratios,
        "ratio_mean": sum(ratios) / len(ratios),
        "supports_factor_3": all(2.5 < x < 3.5 for x in ratios),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(compact))


if __name__ == "__main__":
    main()

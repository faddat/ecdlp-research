"""Compact verifier (< 60 s): (1) replays the 24-bit adaptive cell S=63 from its seed and checks the
recorded success counts and table size, every success being re-verified by [k]P == Q inside online();
(2) refits c and the OLS exponents from the stored per-walk data for both designs (no bootstrap)."""
import json, math, random
import tradeoff, analyze
def point_exponents(cells):
    pts = []
    for cl in cells:
        w = cl["walks"]; N = len(w)
        nB = analyze.counts(w, cl["L_pred"])
        c, _ = analyze.fit_c(nB, N, cl["S"], cl["r"], cl["L_pred"])
        pts.append((math.log(cl["S"]), math.log(cl["r"]), math.log(math.sqrt(cl["r"] * math.log(2) / (c * cl["S"])))))
    a = analyze.ols([(p[0], p[1]) for p in pts], [p[2] for p in pts])
    return round(a[1], 3), round(a[2], 3)
def main():
    ad = analyze.load("cells_adaptive.json"); fx = analyze.load("cells_fixed.json")
    bits = 24
    crng = random.Random(1000 + bits)
    curve = tradeoff.make_curve(bits, crng)
    p, b, n, P = curve
    first = ad[0]
    assert first["bits"] == bits and first["r"] == n
    e = 0.25
    S = max(8, round(n ** e))
    assert S == first["S"]
    cell = tradeoff.run_cell(bits, S, curve, 5000 + bits * 100 + int(e * 100), 400)
    replay_ok = analyze.counts(cell["walks"], cell["L_pred"]) == analyze.counts(first["walks"], first["L_pred"]) and cell["table_size"] == first["table_size"]
    ea = point_exponents(ad); ef = point_exponents(fx)
    print(json.dumps({"ok": bool(replay_ok), "replay_matches": replay_ok, "adaptive_exponents_S_r": ea, "fixed_theta_exponents_S_r": ef,
                      "cells": [len(ad), len(fx)]}))
main()

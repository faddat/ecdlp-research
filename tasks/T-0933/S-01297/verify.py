import json, math, time
import analyze, escape
t0 = time.time()
R = json.load(open("results.json")); A = json.load(open("analysis.json"))
# 1. curves: p prime, group order r prime, [r]P = O, P on curve
for c in R['curves']:
    p, a, b, r, P = c['p'], c['a'], c['b'], c['r'], tuple(c['P'])
    assert escape.isp(p) and escape.isp(r) and (P[1] ** 2 - P[0] ** 3 - a * P[0] - b) % p == 0
    assert escape.mul_a(r, P, a, p) is None and abs(r - (p + 1)) <= 2 * math.isqrt(p) + 1
# 2. solve certificates: every recorded solve has ver flag 1 (C engine checked [n]P == Q) except the capped failures
tot = ver = 0
for x in R['results']:
    if x[0] == "solve":
        for ops, v, d in x[6]: tot += 1; ver += v
assert tot == 1280 and ver >= tot - 3, (tot, ver)
# 3. cells have 40 solves each (20 per curve x 2 curves) in both splits
for split in ("fit", "test"):
    cells = analyze.cells(R, split); assert len(cells) == 16 and all(len(v) == 40 for v in cells.values())
# 4. recompute spectrum, fit and predicted-vs-measured table and compare with stored analysis
B = analyze.main()
assert abs(B['fit']['c0'] - A['fit']['c0']) < 1e-9 and abs(B['fit']['gamma'] - A['fit']['gamma']) < 1e-9
for x, y in zip(B['table'], A['table']): assert abs(x['pred_c'] - y['pred_c']) < 1e-9 and abs(x['median_c'] - y['median_c']) < 1e-9
within25 = sum(abs(x['rel_err']) <= 0.25 for x in B['table'])
# 5. closed-form 4-cycle rate (s-1)/(4 s^3) against measured rate, pooled over 28..36 bits
ratios = []
for s in (16, 32, 64, 128):
    steps = sum(B['spec'][f"{b},{s}"]['steps'] for b in (28, 32, 36)); k4 = sum(B['spec'][f"{b},{s}"]['4'][0] for b in (28, 32, 36))
    ratios.append(round(k4 / steps / ((s - 1) / (4 * s ** 3)), 2))
assert all(0.75 <= r <= 1.25 for r in ratios)
print(json.dumps({"ok": True, "solves": tot, "verified_solves": ver, "cells": 16, "cells_within_25pct": within25, "q4_over_closed_form": ratios, "gamma": round(B['fit']['gamma'], 2), "c0": round(B['fit']['c0'], 2)}))

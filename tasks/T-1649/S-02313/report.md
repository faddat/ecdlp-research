# T-1649 (R41.3): negation-walk vs order-6 class-walk period-2 cycle rates at matched J — the raw-count claim is refuted; the fresh-entry form of rate(period 2) = 1/(A*J) holds at J=256 within CI and fails by 1.4% at J=64

Paired experiment on the SAME certified prime-order j=0 curves with the same targets, seeds, jump tables, DP density, escape rule (deterministic index+1) and detection window L=12. Four cells: (negation walk A=2, order-6 class walk A=6) x (J=64, J=256), 44-bit curves (r in [1.49e13, 1.86e13], p = 1 mod 3, p = 3 mod 4, b non-square, #E = r prime computed exactly by double interval BSGS), 12 curves x 18 instances = 216 paired instances per cell, 864/864 solves with [k]P == Q AND k == planted secret. Engine: C, Montgomery arithmetic, per-step class-key cycle window (lags 2..12), DP density DB = round(log2(sqrt(r)/3200)) = 10 (identical for both walks), trail cap 20*2^DB, solve cap 30*sqrt(r) (no censored runs).

## 1. Raw integer period-2 event counts and per-addition rates

| cell | solves | lag-2 events (raw) | total additions | rate/addition | A_eff = 1/(J*rate) |
|---|---|---|---|---|---|
| neg, J=64 | 216 | 13,205,052 | 783,491,910 | 0.016854 | 0.93 |
| neg, J=256 | 216 | 1,764,884 | 815,936,851 | 0.002163 | 1.81 |
| g6, J=64 | 216 | 1,321,529 | 456,631,462 | 0.002894 | 5.40 |
| g6, J=256 | 216 | 289,264 | 445,156,937 | 0.000650 | 6.01 |

Raw-count ratio (neg/g6), cluster bootstrap over the 12 curves, B=20000, 95% CI:
- J=64: 5.824, CI [5.256, 6.340] — does NOT contain 3.
- J=256: 3.329, CI [3.141, 3.570] — does NOT contain 3.

**By the pre-registered decision rule (raw per-addition lag-2 rate), the hypothesis is refuted at both J.**

## 2. Why: escape-cascade re-detections are walk-asymmetric

A lag-2 detection followed by the deterministic index+1 escape frequently re-detects at lag 2 next step. Splitting raw counts into FRESH entries (no detection on the previous step) and CHAINED re-detections:
- neg J=64: 54.6% of lag-2 events are chained; g6 J=64: 10.5%.
- neg J=256: 10.1% chained; g6 J=256: 0.07% chained.

The negation walk at small J gets stuck in escape cascades (the escaped map re-enters 2-cycles immediately), the order-6 walk barely does. The raw "period-2 rate" is therefore not a walk-invariant quantity at all — it is entry rate plus a walk- and escape-rule-dependent cascade term.

## 3. Fresh-entry rates: the law holds at J=256, fails by 1.4% at J=64

| cell | fresh lag-2 events | fresh rate | A_eff (fresh) |
|---|---|---|---|
| neg, J=64 | 5,999,642 | 0.0076576 | 2.040 |
| neg, J=256 | 1,586,273 | 0.0019441 | 2.009 |
| g6, J=64 | 1,182,274 | 0.0025891 | 6.035 |
| g6, J=256 | 289,066 | 0.0006494 | 6.016 |

Fresh-entry ratio (neg/g6), same cluster bootstrap:
- J=64: 2.9576, CI [2.9508, 2.9636] — excludes 3 by 1.4%.
- J=256: 2.9939, CI [2.9841, 3.0037] — CONTAINS 3.

A_eff (fresh): neg 2.04 / 2.01 and g6 6.04 / 6.02 at J=64/256 vs the law's prediction A and 6. The law rate(period 2) = 1/(A*J) describes fresh cycle-entry rates to within ~2% at both J, with the small excess concentrated in the negation walk at J=64 (A_eff 2.04 vs 2).

## 4. Verdict

- Literal claim (raw per-addition lag-2 rate exactly 3x, no dependence on escape rule): **refuted** — the ratio is 5.82 at J=64 because of walk-asymmetric escape cascades.
- Entry-rate form of the law (fresh lag-2 events): **supported at J=256** (2.9939, CI contains 3), **off by 1.4% at J=64** (2.9576, CI excludes 3). The direction of the deviation (both A_eff slightly above A, more so for the negation walk at small J) suggests a finite-J correction term, not noise: the CIs are extremely tight (the 216-instance clusters give +-0.2% on the fresh ratio).

## 5. End-to-end cost (separate quantity)

additions/sqrt(r/A) per cell (mean over instances, cluster-bootstrap CI): neg J=64: 1.223 [1.119, 1.325]; neg J=256: 1.274 [1.205, 1.341]; g6 J=64: 1.235 [1.141, 1.334]; g6 J=256: 1.204 [1.128, 1.291]. All four within 6% of each other — the cycle-rate law constrains the cycle-entry rate, not the end-to-end cost; both walks cost the same per sqrt(r/A) despite very different raw lag-2 rates.

## 6. Reproduction

verify.py (stdlib-only, deterministic) recomputes every published aggregate from results.json and re-runs a fresh reduced 8-instance paired experiment with pinned seeds; runtime ~57 s. Final line matches reproduce.expected. Engine rho.c, curves.json (12 certified curves), raw per-instance rows results.json included.

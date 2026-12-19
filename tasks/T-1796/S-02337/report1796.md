# T-1796: DP-lag attribution arm DB=2 - does the m=32 KS excess fall to <= 1.15x?

Question (R43-line follow-up to S-02211/T-1666): the multi-target rho engine exceeds
the Kuhn-Struik sqrt(m) prediction by 1.50x/1.39x at m = 32 with DB = 8 and by
1.24x/1.28x with DB = 4; the DB = 2 arm tests whether thinning the DP lag to
negligible drives the m = 32 excess under 1.15x.

## Setup (engine parameters identical to S-02211)

Same engine binary source (bench1666.c, recompiled), same certified curves
(curves1666.json, 5 per size at 30 and 34 bits), same paired-session protocol and
seed stream (rng seed 1666001, sessions regenerated and cross-checked against the
original rows in collect1666_arms.py), same m grid {1,2,4,8,16,32}, only the DP
density changed to DB = 2. 240 solves, 20 paired sessions per size, every target
solution verified in-engine (sol == planted n and [sol]P == Q asserted per run).
Driver shipped as collect1768_db2.py.

## Results (all recomputed by verify1796.py from data1768_db2.jsonl)

Excess ratio (measured / KS prediction sqrt(pi/(2m))) with cluster-bootstrap 95% CIs
(resampling the 20 sessions per size):

- 30 bits, m = 32: 1.1225, CI [1.0951, 1.1494].
- 34 bits, m = 32: 1.1413, CI [1.0976, 1.1865].

Fitted sqrt(m) slope (log-log regression of normalized additions on m): -0.5027 at
30 bits, -0.4988 at 34 bits - the sqrt(m) amortization exponent itself is confirmed
essentially exactly (-1/2), so the excess is a constant-factor offset, not a
different amortization law.

## Verdict

The <= 1.15x bound at m = 32 is REFUTED at 34 bits (CI [1.0981, 1.1877] lies entirely
above 1.15) and marginal at 30 bits (CI [1.0944, 1.1504] straddles 1.15 with the
point estimate 1.1225 below it). Reading both sizes together: thinning DB from 8 to
2 reduces the m = 32 excess substantially (1.50 -> 1.12 and 1.39 -> 1.14), confirming
that DP lag was the dominant contributor, but a residual ~12-14% excess persists even
with a negligible DP lag, so DP lag alone does not explain the whole KS deviation.
Remaining candidate contributors (engine-specific): walker-count coupling to m
(ntame = W/(1+sqrt(m)) schedule), multi-target table collision overhead, and the
constant-factor gap already visible at m = 1 (ratios ~1.07 with wide CIs).

No asymptotic claim: constant-factor comparison at 30/34 bits, 240 verified solves,
seeds and driver shipped.

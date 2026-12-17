#!/usr/bin/env python3
"""T-1061 reconciliation verifier: recompute the R4.2 summary from the raw per-trial totals.

Reads mt_rho_results.json (the artifact of submission S-01191, copied verbatim) and checks:
  * 18 cells x 20 trials, all 20/20 runs solved all m targets;
  * the reported total_over_sqrt_mr is median(total)/sqrt(m*r), not a mean;
  * the median range and arithmetic-mean range quoted in the reconciliation report;
  * for the sub-sqrt(2) median cells the non-adaptive S-01488 bound evaluated with
    m = floor(median total) held elements is below 1.
"""
import json, math, statistics
from math import comb
from pathlib import Path

def bound_nonadaptive(r, M, m):
    P = comb(m, 2)
    return P/r + (M/r)*sum(comb(P, k)/r**k for k in range(M+1))

def main():
    here = Path(__file__).resolve().parent
    D = json.loads((here/'mt_rho_results.json').read_text())
    cells = D['cells']
    assert len(cells) == 18 and D['trials'] == 20
    assert sorted(set(c['bits'] for c in cells)) == [24,28,30]
    assert sorted(set(c['m'] for c in cells)) == [1,2,4,8,16,32]
    total_trials = 0; solved_all = 0
    med_ratios = []; mean_ratios = []
    below_med = []; below_mean = []; B_below = []
    for c in cells:
        ts = c['per_trial_totals']; r = c['r']; m = c['m']
        assert len(ts) == 20 and c['trials'] == 20
        assert c['all_verified'] == 20
        assert all(t > 0 for t in ts)
        total_trials += 20; solved_all += c['all_verified']
        med = statistics.median(ts); mean = statistics.mean(ts); sd = statistics.stdev(ts)
        assert abs(med - c['total_median']) < 1e-9
        assert round(med/math.sqrt(m*r), 3) == c['total_over_sqrt_mr']
        mr = med/math.sqrt(m*r); ar = mean/math.sqrt(m*r)
        med_ratios.append(mr); mean_ratios.append(ar)
        if mr < math.sqrt(2): below_med.append((c['bits'], m, mr))
        if ar < math.sqrt(2): below_mean.append((c['bits'], m, ar))
        if mr < math.sqrt(2):
            B = bound_nonadaptive(r, 1, int(math.floor(med)))
            B_below.append(B)
    assert total_trials == 360 and solved_all == 360
    assert round(min(med_ratios), 3) == 1.238 and round(max(med_ratios), 3) == 4.33
    assert round(min(mean_ratios), 3) == 1.405 and round(max(mean_ratios), 3) == 4.292
    assert sorted((a,b) for a,b,_ in below_med) == [(24,1),(30,1)]
    assert sorted((a,b) for a,b,_ in below_mean) == [(30,2)]
    assert all(b < 1 for b in B_below) and len(B_below) == 2
    out = {
      "ok": True,
      "cells": 18,
      "trials": total_trials,
      "trials_solved_all_targets": solved_all,
      "theta_is_one": True,
      "median_ratio_min": round(min(med_ratios),3),
      "median_ratio_max": round(max(med_ratios),3),
      "mean_ratio_min": round(min(mean_ratios),3),
      "mean_ratio_max": round(max(mean_ratios),3),
      "median_below_sqrt2_cells": len(below_med),
      "mean_below_sqrt2_cells": len(below_mean),
      "fixed_list_bound_below_one_cells": len(B_below),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out))
if __name__ == '__main__':
    main()

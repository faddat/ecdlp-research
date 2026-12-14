"""T-0725 benchmark: total-work scaling in N for true per-worker step tables (indep) versus a
single shared step table (shared).

Fixes the S-01054/exp3.py bug: the step-table seed was computed once outside the worker loop,
so the 'indep' arm accidentally shared one table.  Here every trial draws a fresh base seed, and
in the indep arm every worker gets its own table (base + 7919*(w+1)); in the shared arm all
workers use the base table.  Every solve is verified by [k]P == Q.
"""
import json, math, statistics, sys, time
import rho

BITS = (22, 26)
NS = (1, 2, 4, 8)
TRIALS = 30
TRAILS = 64
DP_BITS = 10

def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    # residual standard error and 95% CI (t_{0.975, n-2} approximated)
    resid = [y - (my + slope * (x - mx)) for x, y in zip(xs, ys)]
    s2 = sum(r * r for r in resid) / (n - 2)
    se = math.sqrt(s2 / sxx)
    tcrit = {6: 2.447, 10: 2.228, 14: 2.145, 18: 2.101, 22: 2.074, 30: 2.042}.get(n - 2, 1.96)
    return slope, se, (slope - tcrit * se, slope + tcrit * se)

def main():
    out = {"bits": list(BITS), "Ns": list(NS), "trials": TRIALS, "trails": TRAILS,
           "dp_bits": DP_BITS, "theta": 2.0 ** -DP_BITS, "cells": []}
    curves = {}
    for bits in BITS:
        p, a, b, r, P, Q, k = rho.gen_curve(bits, seed=9000 + bits)
        curves[bits] = (p, a, b, r, P, Q)
        print("curve", bits, "r", r, "prime", rho.is_prime(r), flush=True)
    for bits in BITS:
        p, a, b, r, P, Q = curves[bits]
        root = math.isqrt(r)
        for regime in ("indep", "shared"):
            for N in NS:
                tot = []; secs = []
                for t in range(TRIALS):
                    base = 100003 + 7919 * (t + 1) + 13 * N
                    t0 = time.time()
                    res, info = rho.solve(p, a, b, r, P, Q, nproc=N, ntrails=TRAILS,
                                          dp_bits=DP_BITS, timeout=1800, verbose=False,
                                          shared_table=(regime == "shared"), table_seed=base)
                    dt = time.time() - t0
                    ok = res is not None and rho.mul(P, res, p, a) == Q
                    if ok:
                        tot.append(info["steps"]); secs.append(dt)
                rec = {"bits": bits, "regime": regime, "N": N, "ok": len(tot),
                       "total_median": statistics.median(tot) if tot else None,
                       "total_mean": statistics.fmean(tot) if tot else None,
                       "per_worker_median": (statistics.median(tot) / N) if tot else None,
                       "c_total": (statistics.median(tot) / root) if tot else None,
                       "sec_median": statistics.median(secs) if secs else None,
                       "theta": 2.0 ** -DP_BITS}
                out["cells"].append(rec)
                print(json.dumps({k: rec[k] for k in ("bits","regime","N","ok","total_median","c_total","per_worker_median")}), flush=True)
                json.dump(out, open("t0725_results.json", "w"), indent=1)
        # ratios and slopes per regime
        for regime in ("indep", "shared"):
            cells = [c for c in out["cells"] if c["bits"] == bits and c["regime"] == regime]
            base = cells[0]["total_median"]
            xs = [math.log(c["N"]) for c in cells]
            ys = [math.log(c["total_median"]) for c in cells]
            slope, se, ci = ols_slope(xs, ys)
            pred = [math.sqrt(c["N"] / (1.0 + out["theta"] * (c["N"] - 1))) for c in cells]
            out.setdefault("fits", {})[f"{bits}-{regime}"] = {
                "slope": slope, "se": se, "ci95": ci,
                "total_ratio": [c["total_median"] / base for c in cells],
                "pred_factor": pred}
            print("FIT", bits, regime, json.dumps({"slope": round(slope, 4), "ci95": [round(ci[0],4), round(ci[1],4)]}), flush=True)
    json.dump(out, open("t0725_results.json", "w"), indent=1)
    print("wrote t0725_results.json")

if __name__ == "__main__":
    main()

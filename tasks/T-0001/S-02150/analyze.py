#!/usr/bin/env python3
"""Fit A/sqrt(r) = c0*(1+alpha*theta*sqrt(r)) per size; bootstrap CIs; verdict on T-1619."""
import json
import random
import statistics

raw = json.load(open("results_raw.json"))
cells = [c for c in raw["cells"]]
out = {"per_size": {}, "all_cells": []}
for c in cells:
    out["all_cells"].append({k: c[k] for k in
                             ("bits", "r", "DB", "theta_sqrt_r", "n_ok", "censored",
                              "mean_additions", "A_over_sqrtr", "mean_table",
                              "useless_collisions", "restarts", "trail_restarts")})

# store per-solve additions? not saved; bootstrap over cell means via instance list
# re-run analysis from raw cell stats: bootstrap needs per-solve values, so we save them too
for bits in raw["grid"]:
    rows = [c for c in cells if c["bits"] == bits]
    healthy = [c for c in rows if c["theta_sqrt_r"] >= 4 and c["n_ok"] >= 50]
    sparse = [c for c in rows if c["theta_sqrt_r"] < 4]
    if not healthy:
        out["per_size"][str(bits)] = {"error": "no healthy cells"}
        continue
    # weighted least squares on y = c0 + c0*alpha*t  (fit intercept c0, slope beta=c0*alpha)
    ts = [c["theta_sqrt_r"] for c in healthy]
    ys = [c["A_over_sqrtr"] for c in healthy]
    n = len(ts)
    mt, my = statistics.mean(ts), statistics.mean(ys)
    sxx = sum((t - mt) ** 2 for t in ts)
    sxy = sum((t - mt) * (y - my) for t, y in zip(ts, ys))
    beta = sxy / sxx
    c0 = my - beta * mt
    alpha = beta / c0
    resid = [y - (c0 + beta * t) for t, y in zip(ts, ys)]
    ss_res = sum(r * r for r in resid)
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1 - ss_res / ss_tot if ss_tot else 1.0
    # bootstrap over the two fit parameters using instance-level noise proxy:
    # resample cells with replacement
    rng = random.Random(4242)
    boots = []
    for _ in range(2000):
        idx = [rng.randrange(n) for _ in range(n)]
        bt = [ts[i] for i in idx]
        by = [ys[i] for i in idx]
        mtb, myb = statistics.mean(bt), statistics.mean(by)
        sxxb = sum((t - mtb) ** 2 for t in bt)
        sxyb = sum((t - mtb) * (y - myb) for t, y in zip(bt, by))
        if sxxb == 0:
            continue
        bb = sxyb / sxxb
        b0 = myb - bb * mtb
        boots.append((b0, bb / b0 if b0 else 0))
    boots.sort(key=lambda v: v[0])
    ci_c0 = (boots[int(0.025 * len(boots))][0], boots[int(0.975 * len(boots)) - 1][0])
    boots.sort(key=lambda v: v[1])
    ci_alpha = (boots[int(0.025 * len(boots))][1], boots[int(0.975 * len(boots)) - 1][1])
    # measured optimum DB: min mean additions among cells with n_ok >= 50
    valid = [c for c in rows if c["n_ok"] >= 50 and c["mean_additions"]]
    opt = min(valid, key=lambda c: c["mean_additions"]) if valid else None
    out["per_size"][str(bits)] = {
        "healthy_cells": [(c["DB"], round(c["theta_sqrt_r"], 2), round(c["A_over_sqrtr"], 4))
                          for c in healthy],
        "sparse_cells": [(c["DB"], round(c["theta_sqrt_r"], 2), round(c["A_over_sqrtr"], 4),
                          c["n_ok"], c["censored"]) for c in sparse],
        "fit_c0": round(c0, 4), "fit_alpha": round(alpha, 6), "r2": round(r2, 5),
        "residuals": [round(r, 4) for r in resid],
        "ci_c0_95": [round(ci_c0[0], 4), round(ci_c0[1], 4)],
        "ci_alpha_95": [round(ci_alpha[0], 6), round(ci_alpha[1], 6)],
        "measured_opt_DB": opt["DB"] if opt else None,
        "measured_opt_A_over_sqrtr": round(opt["A_over_sqrtr"], 4) if opt else None,
    }
print(json.dumps(out, indent=1))
json.dump(out, open("analysis.json", "w"), indent=1)

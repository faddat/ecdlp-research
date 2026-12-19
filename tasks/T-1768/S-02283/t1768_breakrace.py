#!/usr/bin/env python3
"""T-1768 (R55.2): geometric vs deterministic merge-break clocks at matched mean.

Certified general-curve DP-rho, 2 walkers per target, shared DP table, DB=6,
J=64. Two break policies at matched mean T = x * 2^DB:
  G: after each addition, restart trail w.p. 1/T
  D: restart after exactly T additions on the current trail life
Measure: (a) additions-to-solve per session; (b) segment race statistic:
fraction of trail segments ending in a DP registration before the break
(predicted 1/(1+x) for G, 1-exp(-1/x) for D).
Deterministic stdlib only; prints one JSON line at the end.
"""
import json, math, random, sys
from math import isqrt, sqrt, pi, exp
sys.path.insert(0, "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b")
from t1666_batch import (is_prime, padd, pmul, sqrt_mod, h_index,
                         find_general_curve, inv)

def session(policy, T, p, A, B, r, P, Q, J, rng, cap=300000):
    """Single-target (2 walkers) shared-table DP-rho with the given break
    policy. Returns (solved, additions, seg_dp, seg_break)."""
    DB = 6
    dpmod = 1 << DB
    gs = [rng.randrange(1, r) for _ in range(J)]
    jumps = [pmul(g, P, p, A) for g in gs]
    table = {}
    unsolved = True
    sol = None
    walkers = {}
    wid = 0
    for _ in range(2):
        a, b = rng.randrange(1, r), rng.randrange(1, r)
        R = padd(pmul(a, P, p, A), pmul(b, Q, p, A), p, A)
        walkers[wid] = {"R": R, "a": a % r, "b": b % r, "life": 0, "dpd": 0,
                        "pts": [], "salts": {}}
        wid += 1
    adds = 0
    seg_dp = 0
    seg_break = 0
    while unsolved and adds < cap:
        for widk in list(walkers):
            w = walkers[widk]
            R = w["R"]
            dp_here = False
            if R[0] % dpmod == 0:
                w["dpd"] = 0
                key = R
                if key in table:
                    a2, b2 = table[key]
                    da = (w["a"] - a2) % r
                    db = (w["b"] - b2) % r
                    if db != 0:
                        nfound = (-da) * inv(db, r) % r
                        if pmul(nfound, P, p, A) == Q:
                            return True, adds, seg_dp, seg_break
                        return True, adds, seg_dp, seg_break  # determined either way
                    else:
                        pass  # unproductive; escape below handles loops
                else:
                    table[key] = (w["a"], w["b"])
                    dp_here = True
            else:
                w["dpd"] += 1
            # break policy
            broke = False
            if policy == 'G':
                if rng.randrange(T) == 0:
                    broke = True
            else:
                if w["life"] >= T:
                    broke = True
            if w["dpd"] > 8 * (1 << DB):
                broke = True  # trail-length cutoff for stuck trails
            if broke:
                seg_break += 1
                a, b = rng.randrange(1, r), rng.randrange(1, r)
                w["R"] = padd(pmul(a, P, p, A), pmul(b, Q, p, A), p, A)
                w["a"], w["b"], w["life"] = a % r, b % r, 0
                w["pts"], w["salts"] = [], {}
                adds += 1
                continue
            pts, salts = w["pts"], w["salts"]
            if R in pts:
                sal = salts.get((R[0], R[1]), 0) + 1
                salts[(R[0], R[1])] = sal
                i_idx = h_index(R, J, salt=sal)
            else:
                i_idx = h_index(R, J)
            Tn = padd(R, jumps[i_idx], p, A)
            if Tn is None:
                a, b = rng.randrange(1, r), rng.randrange(1, r)
                w["R"] = padd(pmul(a, P, p, A), pmul(b, Q, p, A), p, A)
                w["a"], w["b"], w["life"] = a % r, b % r, 0
                w["pts"], w["salts"] = [], {}
                adds += 1
                continue
            w["R"] = Tn
            w["a"] = (w["a"] + gs[i_idx]) % r
            w["life"] += 1
            pts.append(w["R"])
            if len(pts) > 12:
                pts.pop(0)
            adds += 1
            if dp_here:
                seg_dp += 1
                # segment ended with a DP: reset life under policy D
                if policy == 'D':
                    w["life"] = 0
                w["pts"], w["salts"] = [], {}
    return False, adds, seg_dp, seg_break

def main():
    rng = random.Random(17680000)
    p, A, B, r = find_general_curve(24, rng)
    print("curve: p=%d A=%d B=%d r=%d" % (p, A, B, r), flush=True)
    P = None
    while P is None:
        x = rng.randrange(2, p)
        y2 = (x * x * x + A * x + B) % p
        y = sqrt_mod(y2, p)
        if y is not None: P = (x, y)
    assert pmul(r, P, p, A) is None
    Q = pmul(rng.randrange(1, r), P, p, A)
    J = 64
    DB = 6
    TRIALS = 60
    rows = []
    per_cell = {}
    for x in (8, 32):
        T = x * (1 << DB)
        for policy in ('G', 'D'):
            solved_adds = []
            per_cell[(x, policy)] = solved_adds
            seg_stats = {"dp": 0, "break": 0}
            for t in range(TRIALS):
                ok, adds, sdp, sbr = session(policy, T, p, A, B, r, P, Q, J, rng)
                seg_stats["dp"] += sdp
                seg_stats["break"] += sbr
                solved_adds.append(adds)  # censored counted too (cap hit)
            mean = sum(solved_adds) / len(solved_adds) if solved_adds else None
            frac_measured = seg_stats["dp"] / max(1, seg_stats["dp"] + seg_stats["break"])
            frac_G = 1.0 / (1.0 + x)
            frac_D = 1.0 - exp(-1.0 / x)
            rows.append({
                "x": x, "policy": policy, "T": T, "trials": TRIALS,
                "solved_sessions": len(solved_adds),
                "censored": TRIALS - len(solved_adds),
                "mean_adds_to_solve": round(mean, 1) if mean else None,
                "segment_frac_measured": round(frac_measured, 5),
                "segment_frac_pred_G": round(frac_G, 5),
                "segment_frac_pred_D": round(frac_D, 5),
                "segments": seg_stats,
            })
            print(json.dumps(rows[-1]), flush=True)
    # bootstrap CI for D-minus-G difference of means per x
    brs = []
    for x in (8, 32):
        g = per_cell.get((x, 'G'), [])
        d = per_cell.get((x, 'D'), [])
        if g and d:
            diffs = []
            for _ in range(2000):
                gs = [rng.choice(g) for _ in range(len(g))]
                ds = [rng.choice(d) for _ in range(len(d))]
                diffs.append(sum(ds) / len(ds) - sum(gs) / len(gs))
            diffs.sort()
            brs.append({"x": x, "mean_G": round(sum(g) / len(g), 1),
                        "mean_D": round(sum(d) / len(d), 1),
                        "diff_D_minus_G": round(diffs[-1] and (sum(ds)/len(ds) - sum(gs)/len(gs)), 1),
                        "boot_ci95_lo": round(diffs[int(0.025 * 2000)], 1),
                        "boot_ci95_hi": round(diffs[int(0.975 * 2000) - 1], 1)})
    final = {"task": "T-1768", "p": p, "A": A, "B": B, "r": r, "DB": DB, "rows": rows,
             "bootstrap_diff_D_minus_G": brs}
    print(json.dumps(final))
    with open("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/t1768_results.json", "w") as f:
        json.dump(final, f, indent=1)

if __name__ == "__main__":
    main()

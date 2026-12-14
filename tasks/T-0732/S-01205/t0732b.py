"""T-0732 (revision): capacity distribution and hit rates from ONE common walk and table structure.

Per curve: a single fixed 32-jump table is used for every walk (capacity walks and target
walks).  Capacity: 200 independent starting points, distinct classes until the first repeat.
Hit rates: D/sqrt(N) in {0.5,1,2,4,8}; the table of D classes is built from restarted walks
with the same jump table; 200 independent target walks (random Q, random starting offset) run
until a table hit or the first class repeat.  Every recovered scalar is verified by [n]P == Q.
"""
import json, math, random, statistics, time, sys
from multiprocessing import Pool
import g6

def make_curve(bits, seed):
    c = g6.gen_j0(bits, seed)
    p, b, r, P = c["p"], c["b"], c["r"], c["P"]
    beta = g6.cube_root_unity(p); betasq = beta * beta % p
    lam = g6.lam_scalar(p, b, r, P, beta)
    steps = g6.build_steps(p, b, r, P, 32, seed + 7)
    return {"p": p, "b": b, "r": r, "P": P, "beta": beta, "betasq": betasq, "lam": lam,
            "steps": steps, "N": (r - 1) // 6 + 1, "bits": bits}

def canon(cfg, x, y):
    p, beta, betasq, lam, r = cfg["p"], cfg["beta"], cfg["betasq"], cfg["lam"], cfg["r"]
    xs = [x, beta * x % p, betasq * x % p]
    j = 0
    if xs[1] < xs[j]: j = 1
    if xs[2] < xs[j]: j = 2
    xc = xs[j]; yc = y; neg = 0
    if yc > (p - 1) // 2:
        yc = p - yc; neg = 1
    nu = 1
    for _ in range(j): nu = nu * lam % r
    if neg: nu = (-nu) % r
    return xc, yc, nu

def step(cfg, x, y, last=-1):
    p = cfg["p"]
    tab = cfg["steps"]; n = len(tab)
    xc0, _, _ = canon(cfg, x, y)
    i = ((xc0 * 0x9E3779B97F4A7C15) >> 20) % n
    if i == last:
        i += 1
        if i == n: i = 0
    sx, sy, s = tab[i]
    R2 = g6.add((x, y), (sx, sy), p)
    if R2 is None: return None
    xc, yc, nu = canon(cfg, R2[0], R2[1])
    return xc, yc, nu, s, i

def capacity_walk(cfg, rng):
    p, r = cfg["p"], cfg["r"]
    R = g6.mul(cfg["P"], rng.randrange(1, r), p)
    seen = set(); last = -1
    while True:
        out = step(cfg, R[0], R[1], last)
        if out is None: return len(seen)
        xc, yc, nu, s, last = out
        R = (xc, yc)
        if xc in seen: return len(seen)
        seen.add(xc)

def build_table(cfg, D, rng):
    p, r = cfg["p"], cfg["r"]
    table = {}
    while len(table) < D:
        a0 = rng.randrange(1, r)
        R = g6.mul(cfg["P"], a0, p); ac = a0
        seen = set(); last = -1
        while len(table) < D:
            out = step(cfg, R[0], R[1], last)
            if out is None: break
            xc, yc, nu, s, last = out
            ac = (ac + s) % r; ac = ac * nu % r
            R = (xc, yc)
            if xc not in table: table[xc] = ac
            if xc in seen: break
            seen.add(xc)
    return table

def hit_trial(cfg, table, trial_id):
    p, r = cfg["p"], cfg["r"]
    rng = random.Random(900000 + trial_id)
    ktrue = rng.randrange(2, r)
    Q = g6.mul(cfg["P"], ktrue, p)
    o0 = rng.randrange(1, r)
    R = g6.add(Q, g6.mul(cfg["P"], o0, p), p)
    if R is None: return {"hit": False, "steps": 0, "verified": False}
    alpha = 1; off = o0
    seen = set(); steps = 0; last = -1
    while True:
        out = step(cfg, R[0], R[1], last)
        if out is None: return {"hit": False, "steps": steps, "verified": False}
        xc, yc, nu, s, last = out
        off = (off + s * g6.inv(alpha, r)) % r
        alpha = alpha * nu % r
        R = (xc, yc)
        steps += 1
        a = table.get(xc)
        if a is not None:
            n = (a * g6.inv(alpha, r) - off) % r
            return {"hit": True, "steps": steps, "verified": g6.mul(cfg["P"], n, p) == Q}
        if xc in seen: return {"hit": False, "steps": steps, "verified": False}
        seen.add(xc)

def cap_batch(args):
    bits, wid, n = args
    cfg = W[bits]
    return [capacity_walk(cfg, random.Random(500000 + 7919 * (wid * 1000 + k) + bits)) for k in range(n)]

def table_job(args):
    bits, ratio, D = args
    cfg = CURVES[bits]
    t0 = time.time()
    table = build_table(cfg, D, random.Random(31337 + bits + ratio * 1000))
    return bits, ratio, len(table), round(time.time() - t0, 1)

def hit_batch(args):
    bits, ratio, wid, n = args
    cfg = W[bits]
    sn = math.isqrt(cfg["N"])
    D = int(ratio * sn)
    table = build_table(cfg, D, random.Random(31337 + bits + int(ratio * 1000)))
    out = []
    for k in range(n):
        rec = hit_trial(cfg, table, wid * 10000 + k + int(ratio * 100) + bits * 1000000)
        out.append(rec)
    return out

CURVES = {}
W = {}

def initw(curves):
    global W
    W = curves

def main():
    out = {"sizes": [36, 40], "trials_per_cell": 200, "capacity_walks": 200, "curves": {}, "cells": []}
    for bits in (36, 40):
        c = make_curve(bits, seed=3000 + bits)
        CURVES[bits] = c
        out["curves"][str(bits)] = {"p": c["p"], "r": c["r"], "N": c["N"], "sqrtN": math.isqrt(c["N"])}
        print("curve", bits, "r bits", c["r"].bit_length(), "N", c["N"], "sqrtN", math.isqrt(c["N"]), flush=True)
    caps = {}
    with Pool(6, initializer=initw, initargs=(CURVES,)) as pool:
        for bits in (36, 40):
            jobs = [(bits, w, 34) for w in range(6)]
            batches = pool.map(cap_batch, jobs)
            vals = [v for b in batches for v in b]
            caps[bits] = vals
            vals_sorted = sorted(vals)
            sn = math.isqrt(CURVES[bits]["N"])
            rec = {"bits": bits, "n": len(vals), "median": statistics.median(vals),
                   "mean": statistics.fmean(vals), "min": min(vals), "max": max(vals),
                   "p10": vals_sorted[len(vals)//10], "p90": vals_sorted[9*len(vals)//10],
                   "median_over_sqrtN": round(statistics.median(vals) / sn, 4),
                   "short_frac_below_0.1sqrtN": round(sum(1 for v in vals if v < 0.1 * sn) / len(vals), 3),
                   "short_frac_below_0.25sqrtN": round(sum(1 for v in vals if v < 0.25 * sn) / len(vals), 3),
                   "sd_ln": round(statistics.pstdev([math.log(v) for v in vals]), 3)}
            out["curves"][str(bits)]["capacity"] = rec
            print("CAP", json.dumps(rec), flush=True)
    for bits in (36, 40):
        sn = math.isqrt(CURVES[bits]["N"]); N = CURVES[bits]["N"]
        for ratio in (0.5, 1, 2, 4, 8):
            procs = 3 if (bits == 40 and ratio >= 4) else 6
            per = 200 // procs
            jobs = [(bits, ratio, w, per) for w in range(procs)]
            with Pool(procs, initializer=initw, initargs=(CURVES,)) as pool:
                batches = pool.map(hit_batch, jobs)
            res = [r for b in batches for r in b]
            hits = sum(1 for r in res if r["hit"])
            ver = sum(1 for r in res if r["hit"] and r["verified"])
            pred = 1 - sum((1 - int(ratio * sn) / N) ** T for T in caps[bits]) / len(caps[bits])
            p = hits / len(res)
            se = math.sqrt(pred * (1 - pred) / len(res))
            cell = {"bits": bits, "ratio": ratio, "D": int(ratio * sn), "n": len(res),
                    "hits": hits, "verified": ver, "hit_rate": round(p, 4),
                    "ensemble_pred": round(pred, 4),
                    "z": round((p - pred) / se, 2) if se > 0 else None,
                    "mean_steps": round(statistics.fmean([r["steps"] for r in res]), 1)}
            out["cells"].append(cell)
            print("CELL", json.dumps(cell), flush=True)
            json.dump(out, open("t0732b_results.json", "w"), indent=1)
    chi = 0.0; dof = 0
    for c in out["cells"]:
        n = c["n"]; e = c["ensemble_pred"] * n; o = c["hits"]
        if e > 1 and e < n - 1:
            chi += (o - e) ** 2 / (e * (1 - c["ensemble_pred"]))
            dof += 1
    out["pooled_chi2"] = chi; out["pooled_dof"] = dof
    print("CHI2", round(chi, 1), "dof", dof, flush=True)
    json.dump(out, open("t0732b_results.json", "w"), indent=1)
    print("wrote t0732b_results.json")

if __name__ == "__main__":
    main()

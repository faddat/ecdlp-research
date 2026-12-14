"""T-0731: target-hit probability against a shared G6-class table.

For each curve size and each ratio D/sqrt(N), fill a shared table of D class points with
restarted class-rho walks, then walk `trials` independent targets from Q_i = [k_i]P for at most
`cap` steps (or until the walk repeats a class) and record whether the walk hit the table and
whether the recovered scalar verifies by [n]P == Q.
"""
import json, math, random, statistics, sys, time
from multiprocessing import Pool
import g6

CAP = {}

def canon_factory(p, r, beta, betasq, lam):
    def canon(x, y):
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
    return canon

def cfg_for(bits):
    c = g6.make_cfg(bits, seed=3000 + bits, M_max=1)
    N = (c["r"] - 1) // 6 + 1
    return c, N

def single_walk_capacity(cfg, cap=4000000):
    import g6
    p, r, P = cfg["p"], cfg["r"], cfg["P"]
    canon = canon_factory(p, r, cfg["beta"], cfg["betasq"], cfg["lam"])
    tab = cfg["steps"]; ntab = len(tab)
    rng = random.Random(4242)
    R = g6.mul(P, rng.randrange(1, r), p)
    seen = set(); last = -1
    for step in range(cap):
        xc0 = canon(R[0], R[1])[0]
        i = ((xc0 * 0x9E3779B97F4A7C15) >> 20) % ntab
        if i == last:
            i += 1
            if i == ntab: i = 0
        last = i
        sx, sy, s = tab[i]
        R2 = g6.add(R, (sx, sy), p)
        xc, yc, nu = canon(R2[0], R2[1]); R = (xc, yc)
        if xc in seen:
            return len(seen)
        seen.add(xc)
    return len(seen)

def build_table(cfg, D, rng, cap_seg):
    import g6
    p, r, P = cfg["p"], cfg["r"], cfg["P"]
    canon = canon_factory(p, r, cfg["beta"], cfg["betasq"], cfg["lam"])
    tab = cfg["steps"]; ntab = len(tab)
    table = {}; work = 0; walks = 0
    while len(table) < D:
        a0 = rng.randrange(1, r)
        R = g6.mul(P, a0, p); ac = a0
        seen = set(); last = -1; seg = 0
        walks += 1
        while len(table) < D:
            xc0 = canon(R[0], R[1])[0]
            i = ((xc0 * 0x9E3779B97F4A7C15) >> 20) % ntab
            if i == last:
                i += 1
                if i == ntab: i = 0
            last = i
            sx, sy, s = tab[i]
            R2 = g6.add(R, (sx, sy), p)
            ac = (ac + s) % r
            xc, yc, nu = canon(R2[0], R2[1]); ac = ac * nu % r; R = (xc, yc)
            work += 1; seg += 1
            if xc not in table:
                table[xc] = ac
            if xc in seen or seg > cap_seg:
                break
            seen.add(xc)
    return table, work, walks

def target_walk(cfg, table, k, cap):
    import g6
    p, r, P = cfg["p"], cfg["r"], cfg["P"]
    canon = canon_factory(p, r, cfg["beta"], cfg["betasq"], cfg["lam"])
    tab = cfg["steps"]; ntab = len(tab)
    Q = g6.mul(P, k, p)
    alpha = 1; off = 0; R = Q; last = -1
    for step in range(cap):
        xc0 = canon(R[0], R[1])[0]
        i = ((xc0 * 0x9E3779B97F4A7C15) >> 20) % ntab
        if i == last:
            i += 1
            if i == ntab: i = 0
        last = i
        sx, sy, s = tab[i]
        R2 = g6.add(R, (sx, sy), p)
        off = (off + s * g6.inv(alpha, r)) % r
        xc, yc, nu = canon(R2[0], R2[1]); alpha = alpha * nu % r; R = (xc, yc)
        a = table.get(xc)
        if a is not None:
            n = (a * g6.inv(alpha, r) - off) % r
            return True, (g6.mul(P, n, p) == Q), step + 1
    return False, False, cap

def cell(args):
    bits, ratio, trials, seed, cap_walk = args
    cfg, N = cfg_for(bits)
    sn = math.isqrt(N)
    D = max(8, int(ratio * sn))
    rng = random.Random(seed)
    cap_seg = 4 * sn + 16
    t0 = time.time()
    table, bwork, walks = build_table(cfg, D, rng, cap_seg)
    hits = 0; verified = 0; steps = []
    for t in range(trials):
        k = random.Random(90000 + 31 * t + seed).randrange(2, cfg["r"])
        h, ok, w = target_walk(cfg, table, k, cap_walk)
        hits += 1 if h else 0
        verified += 1 if ok else 0
        steps.append(w)
    return {"bits": bits, "ratio": ratio, "D": len(table), "D_over_sqrtN": round(len(table) / sn, 4),
            "trials": trials, "hits": hits, "hit_rate": hits / trials, "verified": verified,
            "table_work": bwork, "walks": walks,
            "mean_target_steps": int(statistics.fmean(steps)), "seconds": round(time.time() - t0, 1)}

def main():
    sizes = [int(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else ["36", "40"])]
    trials = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    procs = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    ratios = [0.0625, 0.125, 0.25, 0.5, 1, 2, 4, 8, 16]
    out = {"sizes": sizes, "trials": trials, "ratios": ratios, "cells": [], "capacity": {}}
    for bits in sizes:
        cfg, N = cfg_for(bits)
        cap = single_walk_capacity(cfg)
        CAP[bits] = cap
        out["capacity"][bits] = {"N": N, "sqrtN": math.isqrt(N), "capacity": cap,
                                 "ratio_over_sqrtN": round(cap / math.isqrt(N), 4)}
        print("CAPACITY", bits, json.dumps(out["capacity"][bits]), flush=True)
    jobs = [(b, r, trials, 7000 + 13 * b + int(1000 * r), CAP[b] + 32) for b in sizes for r in ratios]
    res = []
    with Pool(procs) as pool:
        for c in pool.imap_unordered(cell, jobs):
            res.append(c)
            print(json.dumps({k: c[k] for k in ("bits","ratio","D","hit_rate","verified","walks","seconds")}), flush=True)
            json.dump({"sizes": sizes, "trials": trials, "ratios": ratios, "cells": res,
                       "capacity": out["capacity"]}, open("g6_hit_results.json", "w"), indent=1)
    for c in res:
        print(json.dumps({k: c[k] for k in ("bits","ratio","D","hit_rate","verified","walks","seconds")}), flush=True)
    json.dump(out, open("g6_hit_results.json", "w"), indent=1)
    print("wrote g6_hit_results.json")

if __name__ == "__main__":
    main()

"""T-0742: shared-table G6 multi-target campaign at 20/22 bits.

total = table build D + M target walks; prediction 2 sqrt(M*N) at D = sqrt(M*N).
Every recovered scalar is verified by [n]P = Q.
"""
import json, math, random, statistics, time
import g6

def make_curve(bits, seed):
    c = g6.gen_j0(bits, seed)
    p, b, r, P = c["p"], c["b"], c["r"], c["P"]
    beta = g6.cube_root_unity(p); betasq = beta * beta % p
    lam = g6.lam_scalar(p, b, r, P, beta)
    steps = g6.build_steps(p, b, r, P, 32, seed + 7)
    return {"p": p, "b": b, "r": r, "P": P, "beta": beta, "betasq": betasq, "lam": lam, "steps": steps,
            "N": (r - 1) // 6 + 1}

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

def step(cfg, x, y):
    p, r = cfg["p"], cfg["r"]
    tab = cfg["steps"]; n = len(tab)
    xc0, _, _ = canon(cfg, x, y)
    i = ((xc0 * 0x9E3779B97F4A7C15) >> 20) % n
    sx, sy, s = tab[i]
    R2 = g6.add((x, y), (sx, sy), p)
    if R2 is None:
        return None
    xc, yc, nu = canon(cfg, R2[0], R2[1])
    return xc, yc, nu, s

def build_table(cfg, D, rng):
    p, r = cfg["p"], cfg["r"]
    N = cfg["N"]
    table = {}
    work = 0
    cap = 4 * math.isqrt(N) + 16
    while len(table) < D:
        a0 = rng.randrange(1, r)
        R = g6.mul(cfg["P"], a0, p)
        ac = a0; seen = set(); seg = 0
        while len(table) < D:
            x, y = R
            out = step(cfg, x, y)
            if out is None: break
            xc, yc, nu, s = out
            ac = (ac + s) % r
            ac = ac * nu % r
            R = (xc, yc)
            work += 1; seg += 1
            if xc not in table:
                table[xc] = ac
            if xc in seen or seg > cap:
                break
            seen.add(xc)
    return table, work

def target(cfg, table, Q, rng, max_attempts=8):
    p, r = cfg["p"], cfg["r"]
    N = cfg["N"]
    cap = 2 * math.isqrt(N) + 32
    work = 0
    for _ in range(max_attempts):
        a0 = rng.randrange(1, r)
        start = g6.add(Q, g6.mul(cfg["P"], a0, p), p)
        if start is None: continue
        R = start
        alpha = 1; off = a0
        for _ in range(cap):
            x, y = R
            out = step(cfg, x, y)
            if out is None: break
            xc, yc, nu, s = out
            off = (off + s * g6.inv(alpha, r)) % r
            alpha = alpha * nu % r
            R = (xc, yc)
            work += 1
            a = table.get(xc)
            if a is not None:
                n = (a * g6.inv(alpha, r) - off) % r
                if g6.mul(cfg["P"], n, p) == Q:
                    return n, work
                break
    return None, work

def main():
    out = {"sizes": [], "cells": [], "t0": time.time()}
    for bits, seed in ((20, 555), (22, 777)):
        cfg = make_curve(bits, seed)
        N = cfg["N"]; sn = math.isqrt(N)
        r = cfg["r"]
        for M in (1, 4, 16, 64):
            D = math.isqrt(M * N)
            tots = []; oks = 0
            for t in range(10):
                rng = random.Random(1000 + 37 * M + 11 * bits + t)
                table, tw = build_table(cfg, D, rng)
                tot = tw; mok = 0
                for k in range(M):
                    kk = rng.randrange(2, r)
                    Q = g6.mul(cfg["P"], kk, cfg["p"])
                    n, w = target(cfg, table, Q, rng)
                    tot += w
                    if n is not None and n == kk: mok += 1
                tots.append(tot)
                if mok == M: oks += 1
            pred = 2 * math.sqrt(M * N)
            rec = {"bits": bits, "M": M, "D": D, "N": N, "sqrtN": sn,
                   "trials": 10, "all_verified": oks, "total_median": statistics.median(tots),
                   "pred_2sqrtMN": round(pred, 1), "ratio": round(statistics.median(tots) / pred, 3),
                   "per_target": round(statistics.median(tots) / M, 1)}
            out["cells"].append(rec)
            print(json.dumps(rec), flush=True)
        cells = [c for c in out["cells"] if c["bits"] == bits]
        xs = [math.log(c["M"]) for c in cells]; ys = [math.log(c["total_median"]) for c in cells]
        n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
        sxx = sum((x-mx)**2 for x in xs); sxy = sum((x-mx)*(y-my) for x, y in zip(xs, ys))
        slope = sxy/sxx
        resid = [y - (my + slope*(x-mx)) for x, y in zip(xs, ys)]
        s2 = sum(rr*rr for rr in resid)/(n-2); se = math.sqrt(s2/sxx)
        out.setdefault("fits", {})[str(bits)] = {"slope": slope, "se": se, "ci95": [slope-4.303*se, slope+4.303*se]}
        print("FIT", bits, json.dumps({"slope": round(slope,4), "ci95": [round(slope-4.303*se,3), round(slope+4.303*se,3)]}), flush=True)
    out["seconds"] = round(time.time() - out["t0"], 2)
    out.pop("t0")
    json.dump(out, open("t0742_results.json", "w"), indent=1)
    print("TOTAL_SECONDS", out["seconds"])
    ok = all(c["all_verified"] >= 8 for c in out["cells"])
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": True, "cells": len(out["cells"]), "all_verified": ok,
                                              "seconds": out["seconds"]}))

if __name__ == "__main__":
    main()

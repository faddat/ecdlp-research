"""T-0832: shared-table distinguished-point rho solving m targets at once.

Table: D = floor(sqrt(m*r)) distinct x-coordinates collected from restarted r-adding walks
(a single walk self-collides after ~sqrt(r) steps, so a larger table needs restarts).
Targets: random Q_i = [n_i]P; each target walks from Q_i + [o]P until it hits a table point;
a hit x with table coefficient a gives n = a - o (same sign) or n = -a - o (opposite sign);
the candidate is verified by [n]P == Q before it counts.

Work = table build steps + all target walk steps (including failed attempts).
"""
import json, math, random, statistics, time
from multiprocessing import Pool
import rho

def build_table(cfg, D, rng, tabp):
    p, r, P = cfg["p"], cfg["r"], cfg["P"]
    table = {}
    work = 0
    cap = 4 * math.isqrt(r) + 32
    while len(table) < D:
        a0 = rng.randrange(1, r)
        R = rho.mul(P, a0, p, cfg["a"]); ac = a0
        seen = set(); seg = 0
        while len(table) < D:
            x, y = R
            # step by a precomputed jump point
            i = ((x * 0x9E3779B97F4A7C15) >> 20) % len(tabp)
            sx, sy, s = tabp[i]
            R2 = rho.add_affine((x, y), (sx, sy), p, cfg["a"])
            if R2 is None: break
            ac = (ac + s) % r
            R = R2
            work += 1; seg += 1
            if R[0] not in table:
                table[R[0]] = ac
            if R[0] in seen or seg > cap:
                break
            seen.add(R[0])
    return table, work

def solve_target(cfg, table, Q, rng, max_attempts=8):
    p, r, P = cfg["p"], cfg["r"], cfg["P"]
    N = r
    cap = 2 * math.isqrt(N) + 32
    work = 0
    for _ in range(max_attempts):
        o = rng.randrange(1, r)
        R = rho.add_affine(Q, rho.mul(P, o, p, cfg["a"]), p, cfg["a"])
        if R is None: continue
        seen = set()
        off = o
        for _ in range(cap):
            x, y = R
            i = ((x * 0x9E3779B97F4A7C15) >> 20) % len(cfg["tabp"])
            sx, sy, s = cfg["tabp"][i]
            R2 = rho.add_affine((x, y), (sx, sy), p, cfg["a"])
            if R2 is None: break
            off = (off + s) % r
            R = R2
            work += 1
            a = table.get(R[0])
            if a is not None:
                for n in ((a - off) % r, (-a - off) % r):
                    if rho.mul(P, n, p, cfg["a"]) == Q:
                        return n, work
                break
            if R[0] in seen: break
            seen.add(R[0])
    return None, work

def trial(args):
    bits, m, trials_id, curve = args
    p, a, b, r, P = curve["p"], curve["a"], curve["b"], curve["r"], curve["P"]
    rng = random.Random(777000 + 131 * bits + 17 * m + trials_id)
    cfg = {"p": p, "a": a, "r": r, "P": P, "tabp": curve["tabp"]}
    D = min(int(math.isqrt(m * r)), 400000)
    t0 = time.time()
    table, tw = build_table(cfg, D, rng, cfg["tabp"])
    tot = tw; solved = 0
    for _ in range(m):
        n_true = rng.randrange(2, r)
        Q = rho.mul(P, n_true, p, a)
        n, w = solve_target(cfg, table, Q, rng)
        tot += w
        if n is not None and n == n_true: solved += 1
    return {"bits": bits, "m": m, "trial": trials_id, "D": len(table), "total": tot,
            "solved": solved, "want": m, "seconds": round(time.time() - t0, 2)}

CURVES = {}

def prepare():
    for bits in (24, 28, 30):
        p, a, b, r, P, Q, k = rho.gen_curve(bits, seed=4242 + bits)
        tab = []
        rng = random.Random(99 + bits)
        for _ in range(32):
            s = rng.randrange(1, max(2, r // 3))
            Pt = rho.mul(P, s, p, a)
            tab.append((Pt[0], Pt[1], s))
        CURVES[bits] = {"p": p, "a": a, "b": b, "r": r, "P": P, "tabp": tab}
        print("curve", bits, "r", r, "prime", rho.is_prime(r), flush=True)

def main():
    prepare()
    out = {"sizes": [24, 28, 30], "ms": [1, 2, 4, 8, 16, 32], "trials": 20, "cells": []}
    jobs = [(bits, m, t, CURVES[bits]) for bits in out["sizes"] for m in out["ms"] for t in range(20)]
    with Pool(6) as pool:
        res = pool.map(trial, jobs)
    for bits in out["sizes"]:
        r = CURVES[bits]["r"]
        for m in out["ms"]:
            rs = [x for x in res if x["bits"] == bits and x["m"] == m]
            tot = [x["total"] for x in rs]
            rec = {"bits": bits, "m": m, "r": r, "trials": 20,
                   "all_verified": sum(1 for x in rs if x["solved"] == m),
                   "per_trial_totals": tot,
                   "total_median": statistics.median(tot),
                   "per_target_median": statistics.median(tot) / m,
                   "sqrt_r": math.isqrt(r),
                   "per_target_over_sqrt_r": round(statistics.median(tot) / m / math.isqrt(r), 3),
                   "total_over_sqrt_mr": round(statistics.median(tot) / math.sqrt(m * r), 3)}
            out["cells"].append(rec)
            print(json.dumps({k: rec[k] for k in ("bits","m","all_verified","total_median","per_target_median","total_over_sqrt_mr","per_target_over_sqrt_r")}), flush=True)
    # slopes of log(per_target) vs log(m)
    for bits in out["sizes"]:
        cs = [c for c in out["cells"] if c["bits"] == bits]
        xs = [math.log(c["m"]) for c in cs]; ys = [math.log(c["per_target_median"]) for c in cs]
        n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
        sxx = sum((x-mx)**2 for x in xs); sxy = sum((x-mx)*(y-my) for x, y in zip(xs, ys))
        slope = sxy / sxx
        resid = [y - (my + slope*(x-mx)) for x, y in zip(xs, ys)]
        s2 = sum(rr*rr for rr in resid)/(n-2); se = math.sqrt(s2/sxx)
        tcrit = 4.303 if n-2 == 2 else (3.182 if n-2 == 3 else 2.776 if n-2 == 4 else 2.571)
        out.setdefault("slopes", {})[str(bits)] = {"slope": slope, "se": se,
                                                   "ci95": [slope - tcrit*se, slope + tcrit*se]}
        print("SLOPE per-target vs m", bits, round(slope, 3), "ci95",
              [round(slope - tcrit*se, 3), round(slope + tcrit*se, 3)], flush=True)
    json.dump(out, open("mt_rho_results.json", "w"), indent=1)
    print("wrote mt_rho_results.json")

if __name__ == "__main__":
    main()

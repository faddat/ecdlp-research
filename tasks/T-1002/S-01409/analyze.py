import json, math, random, numpy as np
from sympy import isprime, nextprime, primerange
import census

def boot(x, f=np.mean, n=2000, seed=7):
    rng = np.random.default_rng(seed); x = np.asarray(x, float)
    v = [f(x[rng.integers(0, len(x), len(x))]) for _ in range(n)]
    return float(f(x)), float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))

def part1():
    d = json.load(open("census.json")); out = {}
    xs, ys = [], []
    for bits in ("16", "20", "24", "28", "32", "36", "40", "44"):
        b = [row[1] for row in d[bits]]
        m = boot(np.log2(b))
        out[bits] = {"n": len(b), "median_Bmin": float(np.median(b)), "max_Bmin": max(b),
                     "mean_log2_Bmin_ci": m, "window_upper_bound": int(bits) >= 40}
        if int(bits) <= 36:
            xs += [int(bits)] * len(b); ys += [math.log2(max(v, 2)) for v in b]
    out["safe"] = {}
    for bits in (16, 20, 24, 28):
        b = [r[2] for r in d["safe"] if r[0] == bits]
        out["safe"][bits] = {"n": len(b), "median_Bmin": float(np.median(b)), "max": max(b)}
    # fit log2 Bmin ~ a*log2 r (power law) on full-interval bins
    a, c = np.polyfit(xs, ys, 1); out["power_fit"] = {"slope_log2B_per_bit": float(a), "intercept": float(c)}
    return out

def count_curve(p, a, b, chi, xs):
    f = (xs * xs % p * xs + a * xs + b) % p
    return p + 1 + int(chi[f].sum())

def part2(bits, ncurves, seed):
    rng = random.Random(seed)
    p = nextprime((1 << bits) - 1000 + rng.randrange(900))
    xs = np.arange(p, dtype=np.int64)
    chi = np.full(p, -1, dtype=np.int64); chi[0] = 0
    chi[(xs * xs) % p] = 1; chi[0] = 0
    sp = list(primerange(2, 1 << 12))
    orders = []
    while len(orders) < ncurves:
        a, b = rng.randrange(p), rng.randrange(p)
        if (4 * a ** 3 + 27 * b * b) % p == 0: continue
        orders.append(count_curve(p, a, b, chi, xs))
    lo, hi = census.hasse(p)
    ps = np.array([census.pplus_interval(o, o, sp)[0] for o in orders])
    rngn = np.random.default_rng(seed)
    uni = rngn.integers(lo, hi + 1, ncurves * 5)
    pu = np.concatenate([census.pplus_interval(int(u), int(u), sp) for u in uni])
    res = {"p": p, "n_curves": ncurves}
    for e in (0.3, 0.4, 0.5):
        B = p ** e
        sc = (ps <= B).astype(float); su = (pu <= B).astype(float)
        res[f"frac_smooth_B=p^{e}"] = {"curves": boot(sc), "uniform": boot(su)}
    res["parity_even_frac_curves"] = float(np.mean(np.array(orders) % 2 == 0))
    res["parity_even_frac_uniform"] = float(np.mean(uni % 2 == 0))
    return res

def dickman(u):
    # rho(u) via numerical integration of u*rho'(u) = -rho(u-1)
    if u <= 1: return 1.0
    h = 1e-3; n = int(u / h); rho = [1.0] * (int(1 / h) + 1)
    for i in range(int(1 / h) + 1, n + 1):
        j = i - int(1 / h)
        # trapezoid on rho'(t) = -rho(t-1)/t
        t = i * h
        rho.append(rho[-1] - h * 0.5 * (rho[j] / t + rho[j - 1] / (t - h)))
    return max(rho[-1], 1e-300)

def part3():
    # toy cost model (stated assumptions, NOT proved): per-curve point count cost c_pc = (log2 r)^4 group ops (SEA-like),
    # smoothness prob = rho(log r/log B) (heuristic, Hasse interval treated as random integers),
    # query cost: ECDLP in aux group via Pohlig-Hellman costs sqrt(B) per prime power * log r oracle queries.
    out = {}
    for bits in (32, 64, 128, 256):
        best = None
        for lb in np.arange(8, bits * 0.9, 0.5):
            u = bits / lb; rho = dickman(u)
            search = (bits ** 4) / rho
            query = bits * 2 ** (lb / 2)
            tot = search + query
            if best is None or tot < best[0]: best = (tot, lb, search, query)
        out[bits] = {"log2_B_star": best[1], "log2_total_cost": math.log2(best[0]),
                     "log2_search": math.log2(best[2]), "log2_query": math.log2(best[3]),
                     "generic_rho_cost_log2": bits / 2}
    return out

if __name__ == "__main__":
    R = {"part1": part1(), "part2": {16: part2(16, 400, 3), 20: part2(20, 300, 4)}, "part3": part3()}
    json.dump(R, open("results.json", "w"), indent=1)
    print(json.dumps(R, indent=1)[:6000])

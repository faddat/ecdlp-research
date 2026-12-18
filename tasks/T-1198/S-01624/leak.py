#!/usr/bin/env python3
"""T-1198: statistical-leakage negative control on exhaustively tabulated prime-order toy curves.
Default: 16/18/20 bits (fast). --full adds 22 bits. Needs numpy. Curve generator: cyc_base.py (own code)."""
import sys, math, random, json, argparse
import numpy as np
import cyc_base as cb

def tabulate(E, P, r):
    p, a = E.p, E.a
    xs = np.empty(r, dtype=np.int64); ys = np.empty(r, dtype=np.int64)
    x1, y1 = P
    cx, cy = x1, y1
    for n in range(1, r):
        xs[n] = cx; ys[n] = cy
        if cx == x1:   # doubling (n=1) or inverse (n=r-1 -> next is infinity)
            if n == r - 1: break
            l = (3 * cx * cx + a) * pow(2 * cy, -1, p) % p
        else:
            l = (y1 - cy) * pow(x1 - cx, -1, p) % p
        nx = (l * l - cx - x1) % p
        ny = (l * (cx - nx) - cy) % p
        cx, cy = nx, ny
    return xs[1:], ys[1:]   # arrays indexed by n-1

def chi2_sf(x, df):
    # regularized upper incomplete gamma Q(df/2, x/2)
    s, z = df / 2.0, x / 2.0
    if z <= 0: return 1.0
    if z < s + 1:
        term = total = 1.0 / s
        k = s
        for _ in range(500):
            k += 1; term *= z / k; total += term
            if term < total * 1e-16: break
        return max(0.0, 1.0 - total * math.exp(-z + s * math.log(z) - math.lgamma(s)))
    b = z + 1 - s; c = 1e300; d = 1 / b; h = d
    for i in range(1, 500):
        an = -i * (i - s); b += 2; d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c; c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d; delta = d * c; h *= delta
        if abs(delta - 1) < 1e-15: break
    return h * math.exp(-z + s * math.log(z) - math.lgamma(s))

def chi2_test(f, fc, t, tc):
    tab = np.bincount(f * tc + t, minlength=fc * tc).reshape(fc, tc).astype(float)
    n = tab.sum(); rs = tab.sum(1, keepdims=True); cs = tab.sum(0, keepdims=True)
    exp = rs * cs / n
    m = exp > 0
    stat = float((((tab - exp) ** 2)[m] / exp[m]).sum())
    df = (fc - 1) * (tc - 1)
    return stat, df, chi2_sf(stat, df)

def zq(p):  # inverse normal CDF (Acklam-free: bisection on erfc)
    lo, hi = 0.0, 12.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if 0.5 * math.erfc(mid / math.sqrt(2)) > p: lo = mid
        else: hi = mid
    return lo

def run_size(bits, seed):
    rng = random.Random(f"T1198-{bits}-{seed}")
    E, P, r, _ = cb.make_curve(bits, "G2", rng)
    p = E.p
    xs, ys = tabulate(E, P, r)
    N = len(xs)
    # certification of the table: 1000 random entries by independent double-and-add
    chk = 0
    for _ in range(1000):
        n = rng.randrange(1, r)
        R = E.mul(n, P)
        chk += (R == (int(xs[n - 1]), int(ys[n - 1])))
    full = suite(xs, ys, np.arange(1, r, dtype=np.int64), r, p, N, bits, "full-table (naive)", full_range=r)
    M = (r - 1) // 2          # one representative per +-n orbit: Q=nP and -Q=(r-n)P carry the same information
    half = suite(xs[:M], ys[:M], np.arange(1, M + 1, dtype=np.int64), r, p, M, bits, "half-table (mirror-free)", full_range=M + 1)
    return {"bits": bits, "p": p, "r": r, "certified_entries": chk, "full": full, "half": half}

def suite(xs, ys, ns, r, p, N, bits, label, full_range):
    sq = np.zeros(p, dtype=bool)
    sq[(np.arange(p, dtype=np.int64) ** 2) % p] = True
    feats = {
        "x%2": (xs % 2, 2), "x%3": (xs % 3, 3), "x%5": (xs % 5, 5), "x%7": (xs % 7, 7),
        "y%2": (ys % 2, 2), "y%3": (ys % 3, 3), "leg(x)": (sq[xs].astype(np.int64), 2),
        "leg(x+1)": (sq[(xs + 1) % p].astype(np.int64), 2), "leg(y)": (sq[ys].astype(np.int64), 2),
        "x_top1": ((2 * xs >= p).astype(np.int64), 2), "x_top2": ((4 * xs // p), 4),
        "x_low2": (xs % 4, 4), "y_top1": ((2 * ys >= p).astype(np.int64), 2), "y_top2": (4 * ys // p, 4),
    }
    targs = {
        "n%2": (ns % 2, 2), "n%3": (ns % 3, 3), "n%5": (ns % 5, 5), "n%7": (ns % 7, 7), "n%8": (ns % 8, 8),
        "n_top1": ((2 * (ns - 1) >= full_range - 1).astype(np.int64), 2), "n_top2": (np.minimum(4 * (ns - 1) // max(full_range - 1, 1), 3), 4),
    }
    rows = []
    for fn, (f, fc) in feats.items():
        for tn, (t, tc) in targs.items():
            st, df, pv = chi2_test(f, fc, t, tc)
            rows.append((fn, tn, st, df, pv))
    m = len(rows)
    alpha = 0.05 / m
    g = np.random.default_rng(12345 + bits)
    f2 = feats["x%2"][0]
    plant = np.where(g.random(N) < 0.05, f2, g.integers(0, 2, N)).astype(np.int64)
    pst, pdf, ppv = chi2_test(f2, 2, plant, 2)
    nst, ndf, npv = chi2_test(g.integers(0, 2, N), 2, plant, 2)
    za = zq(alpha / 2); zb = zq(0.2)
    phi_min = (za + zb) / math.sqrt(N)
    sig = [(a, b, round(c, 2), d, pv) for a, b, c, d, pv in rows if pv < alpha]
    pvals = sorted(r_[4] for r_ in rows)
    # calibration: share of p-values below 0.05 and 0.01 should be about 5% and 1% under the null
    return {
        "label": label, "N": N, "pairs": m, "alpha_bonferroni": alpha, "min_p": pvals[0], "n_significant": len(sig),
        "significant": sig, "median_p": pvals[m // 2], "share_p_lt_0.05": sum(1 for v in pvals if v < 0.05) / m,
        "phi_min_detectable_power80": phi_min, "planted_p": ppv, "planted_detected": ppv < alpha,
        "negctl_p": npv, "negctl_flagged": npv < alpha,
        "all_rows": [(a, b, round(c, 3), d, pv) for a, b, c, d, pv in rows],
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true"); ap.add_argument("--out")
    a = ap.parse_args()
    sizes = [16, 18, 20, 22]
    res = [run_size(b, 1) for b in sizes]
    for r_ in res:
        print("bits", r_["bits"], "p", r_["p"], "r", r_["r"], "certified", r_["certified_entries"])
        for k in ("full", "half"):
            d = r_[k]
            print("  ", d["label"], {kk: (round(v, 5) if isinstance(v, float) else v) for kk, v in d.items() if kk not in ("all_rows", "significant", "label")}, "significant:", d["significant"])
    ok = all(r_["certified_entries"] == 1000 and r_["half"]["planted_detected"] and not r_["half"]["negctl_flagged"] and r_["half"]["n_significant"] == 0 for r_ in res)
    if a.out: json.dump(res, open(a.out, "w"), indent=1)
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok)}))

if __name__ == "__main__":
    main()

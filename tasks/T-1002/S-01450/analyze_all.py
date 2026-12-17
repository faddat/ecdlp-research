"""Step 4: Merge census, random-curve, Hurwitz-Kronecker, and full-twist CM data,
pack compact census_data.z85, and compute all fits, bootstrap 95% CIs,
random-vs-uniform-vs-HK tables, random B*(r) proxy, and CM B_CM / W_CM tables."""
import base64, bisect, json, lzma, math, random, time, zlib
from pathlib import Path
import numpy as np

OUT_DIR = Path(__file__).resolve().parent
GRID = [50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000]
BINS = ["16-19", "20-23", "24-27", "28-31", "32-35", "36-39", "40-43", "44-44"]
HS = (1, 2, 4, 8, 16, 32, 64, 128)
KAPPAS = (1, 10, 100, 1000)
DMAX = 400000


def med(vals):
    xs = sorted(vals)
    n = len(xs)
    return float(xs[n // 2]) if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])


def boot_ci(vals, fn=med, reps=2000, seed=11):
    rng = random.Random(seed)
    n = len(vals)
    xs = sorted(fn([vals[rng.randrange(n)] for _ in range(n)]) for _ in range(reps))
    return [float(xs[int(0.025 * reps)]), float(xs[int(0.975 * reps)])]


def cm_cost(r: int, kap: int, D: int, h: int, B: int, Ds):
    L = math.ceil(math.log2(r))
    return L * (kap * (D + h * h) + B + bisect.bisect_right(Ds, D))


def main():
    t0 = time.time()
    cens = json.load(open(OUT_DIR / "census_raw.json"))
    curves = json.load(open(OUT_DIR / "curves_out.json"))
    hk_list = json.load(open(OUT_DIR / "hk_16_19.json"))
    cm_payload = json.loads(zlib.decompress(base64.b85decode((OUT_DIR / "cmdata.z85").read_text())))
    tab = lzma.decompress(base64.b85decode((OUT_DIR / "htab.z85").read_text()))

    # Rebuild HT
    sf = bytearray([1]) * (DMAX + 1)
    for p in range(2, math.isqrt(DMAX) + 1):
        sf[p * p :: p * p] = bytearray(len(sf[p * p :: p * p]))
    fund = [
        n
        for n in range(3, DMAX + 1)
        if (n % 4 == 3 and sf[n]) or (n % 4 == 0 and (n // 4) % 4 in (1, 2) and sf[n // 4])
    ]
    assert len(fund) == len(tab)
    HT = {n: h for n, h in zip(fund, tab) if h > 0}
    Ds = sorted(HT)

    # Merge curves into rows
    rc_map = {x["r"]: x for x in curves["per_prime"]}
    rows = []
    for row in cens["rows"]:
        c = rc_map[row["r"]]
        merged = dict(row)
        merged["rn"] = c["n"]
        merged["rc"] = c["rc"]
        rows.append(merged)

    # Pack compact census_data.z85 (rows + safe + curve witnesses + exact HK table)
    census_packed = {
        "seed": cens["seed"],
        "grid": GRID,
        "rows": rows,
        "safe": cens["safe"],
        "curve_witnesses": curves["witnesses"],
        "legendre_crosschecked": curves["legendre_crosschecked"],
        "hk_16_19": hk_list,
    }
    (OUT_DIR / "census_data.z85").write_text(
        base64.b85encode(zlib.compress(json.dumps(census_packed, separators=(",", ":")).encode(), 9)).decode()
    )

    # ---- Part 1: B_min census & fits (stratified bootstrap, 4000 replicates) ----
    rng = np.random.default_rng(202612171002)
    R = np.array([x["r"] for x in rows], dtype=float)
    Bm = np.array([x["Bmin"] for x in rows], dtype=float)
    binidx = {b: np.array([i for i, x in enumerate(rows) if x["bin"] == b]) for b in BINS}

    bins_bmin = {}
    for b in BINS:
        v = Bm[binidx[b]]
        bins_bmin[b] = dict(
            n=int(len(v)),
            min=int(v.min()),
            median=float(np.median(v)),
            mean=round(float(v.mean()), 2),
            max=int(v.max()),
        )

    safe = cens["safe"]
    safe_summary = {
        "n": len(safe),
        "bmin_min": min(x["Bmin"] for x in safe),
        "bmin_median": med([x["Bmin"] for x in safe]),
        "bmin_max": max(x["Bmin"] for x in safe),
        "by_bin": {
            b: {
                "n": len([x for x in safe if x["bin"] == b]),
                "bmin_min": min(x["Bmin"] for x in safe if x["bin"] == b),
                "bmin_median": med([x["Bmin"] for x in safe if x["bin"] == b]),
                "bmin_max": max(x["Bmin"] for x in safe if x["bin"] == b),
            }
            for b in BINS
        },
    }

    lr = np.log(R)
    llr = np.log(lr)
    x_cep = np.sqrt(lr * llr)
    y = np.log(Bm)

    def fit_cep0(idx):
        return float((x_cep[idx] * y[idx]).sum() / (x_cep[idx] ** 2).sum())

    def fit_cep_aff(idx):
        A = np.vstack([np.ones(len(idx)), x_cep[idx]]).T
        return np.linalg.lstsq(A, y[idx], rcond=None)[0]

    def fit_pow(idx):
        A = np.vstack([np.ones(len(idx)), lr[idx]]).T
        return np.linalg.lstsq(A, y[idx], rcond=None)[0]

    def fit_ll(idx):
        A = np.vstack([np.ones(len(idx)), llr[idx]]).T
        return np.linalg.lstsq(A, y[idx], rcond=None)[0]

    def r2(pred):
        return float(1.0 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum())

    allidx = np.arange(len(rows))
    c0 = fit_cep0(allidx)
    ca0 = fit_cep_aff(allidx)
    p0 = fit_pow(allidx)
    l0 = fit_ll(allidx)

    cb0, cba, pb, lb = [], [], [], []
    for _ in range(4000):
        idx = np.concatenate([rng.choice(binidx[b], len(binidx[b])) for b in BINS])
        cb0.append(fit_cep0(idx))
        cba.append(fit_cep_aff(idx))
        pb.append(fit_pow(idx))
        lb.append(fit_ll(idx))
    cb0 = np.array(cb0)
    cba = np.array(cba)
    pb = np.array(pb)
    lb = np.array(lb)

    fits = dict(
        cep_c=c0,
        cep_c_ci=[float(np.percentile(cb0, 2.5)), float(np.percentile(cb0, 97.5))],
        cep_r2=r2(c0 * x_cep),
        cep_aff_intercept=float(ca0[0]),
        cep_aff_c=float(ca0[1]),
        cep_aff_c_ci=[float(np.percentile(cba[:, 1], 2.5)), float(np.percentile(cba[:, 1], 97.5))],
        cep_aff_r2=r2(ca0[0] + ca0[1] * x_cep),
        pow_intercept=float(p0[0]),
        pow_slope=float(p0[1]),
        pow_slope_ci=[float(np.percentile(pb[:, 1], 2.5)), float(np.percentile(pb[:, 1], 97.5))],
        pow_r2=r2(p0[0] + p0[1] * lr),
        ll_intercept=float(l0[0]),
        ll_slope=float(l0[1]),
        ll_slope_ci=[float(np.percentile(lb[:, 1], 2.5)), float(np.percentile(lb[:, 1], 97.5))],
        ll_r2=r2(l0[0] + l0[1] * llr),
    )

    # ---- Part 2: Uniform vs Random curves & Exact Hurwitz-Kronecker (16-19b) ----
    U = {b: {B: np.array([rows[i]["uc"][str(B)] / rows[i]["L"] for i in binidx[b]]) for B in GRID} for b in BINS}
    Rn = {b: {B: np.array([rows[i]["rc"][str(B)] / rows[i]["rn"] for i in binidx[b]]) for B in GRID} for b in BINS}

    def pooled_mean(dct, B):
        w = np.array([len(binidx[b]) for b in BINS], dtype=float)
        return float(sum(wi * dct[b][B].mean() for wi, b in zip(w, BINS)) / w.sum())

    rates = {}
    for B in GRID:
        row_b = {}
        for b in BINS:
            u, rr = U[b][B], Rn[b][B]
            nb = len(u)
            diffs, rats = [], []
            for _ in range(2000):
                k = rng.integers(0, nb, nb)
                du, dr = float(u[k].mean()), float(rr[k].mean())
                diffs.append(dr - du)
                rats.append(dr / du if du > 0 else np.nan)
            row_b[b] = dict(
                uniform=float(u.mean()),
                random=float(rr.mean()),
                diff=float(rr.mean() - u.mean()),
                diff_ci=[float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))],
                ratio=float(rr.mean() / u.mean()) if u.mean() > 0 else None,
                ratio_ci=[float(np.nanpercentile(rats, 2.5)), float(np.nanpercentile(rats, 97.5))],
            )
        pu, pr = pooled_mean(U, B), pooled_mean(Rn, B)
        diffs, rats = [], []
        for _ in range(2000):
            ks = {b: rng.integers(0, len(binidx[b]), len(binidx[b])) for b in BINS}
            du = sum(len(binidx[b]) * float(U[b][B][ks[b]].mean()) for b in BINS) / len(rows)
            dr = sum(len(binidx[b]) * float(Rn[b][B][ks[b]].mean()) for b in BINS) / len(rows)
            diffs.append(dr - du)
            rats.append(dr / du if du > 0 else np.nan)
        row_b["pooled"] = dict(
            uniform=pu,
            random=pr,
            diff=pr - pu,
            diff_ci=[float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))],
            ratio=pr / pu if pu > 0 else None,
            ratio_ci=[float(np.nanpercentile(rats, 2.5)), float(np.nanpercentile(rats, 97.5))],
        )
        rates[str(B)] = row_b

    # Exact Hurwitz-Kronecker summary on 16-19 bin
    hk_map = {x["r"]: x for x in hk_list}
    hk_summary = {}
    for B in GRID:
        hk_vals = np.array([hk_map[rows[i]["r"]]["hk_smooth6"][str(B)] / (12.0 * rows[i]["r"]) for i in binidx["16-19"]])
        u_vals = U["16-19"][B]
        r_vals = Rn["16-19"][B]
        hk_summary[str(B)] = dict(
            uniform=float(u_vals.mean()),
            hk_exact=float(hk_vals.mean()),
            random_mc=float(r_vals.mean()),
            hk_over_uniform=float(hk_vals.mean() / u_vals.mean()),
            random_over_hk=float(r_vals.mean() / hk_vals.mean()),
        )

    # ---- Part 3A: Random-sampling search-vs-query proxy B*(r) ----
    proxy = {}
    for b in BINS:
        rs = R[binidx[b]]
        rm = float(np.median(rs))
        lg = math.ceil(math.log2(rm))
        nb = len(binidx[b])
        row_p = {"median_r": rm, "L": lg}
        for name, dct in (("uniform", U), ("random", Rn)):
            W = {}
            for B in GRID:
                p = float(dct[b][B].mean())
                if p > 0:
                    W[B] = 4.0 * (rm ** 0.25) / p + B * lg
            Bs = min(W, key=W.get)
            am = []
            for _ in range(1000):
                k = rng.integers(0, nb, nb)
                ww = {
                    B: 4.0 * (rm ** 0.25) / float(dct[b][B][k].mean()) + B * lg
                    for B in GRID
                    if float(dct[b][B][k].mean()) > 0
                }
                am.append(min(ww, key=ww.get))
            row_p[name] = dict(
                Bstar=int(Bs),
                W=float(W[Bs]),
                at_boundary=(Bs == GRID[0] or Bs == GRID[-1]),
                Bstar_boot_range=[int(np.percentile(am, 10)), int(np.percentile(am, 90))],
            )
        proxy[b] = row_p

    # Log-log regressions for B* and W_random over bin medians
    med_lr = np.array([math.log(proxy[b]["median_r"]) for b in BINS])
    def ols_line(xs, ys):
        A = np.vstack([np.ones(len(xs)), xs]).T
        ic, sl = np.linalg.lstsq(A, ys, rcond=None)[0]
        return {"intercept": float(ic), "slope": float(sl)}
    proxy_slopes = {
        "Bstar_uniform": ols_line(med_lr, np.array([math.log(proxy[b]["uniform"]["Bstar"]) for b in BINS])),
        "Bstar_random": ols_line(med_lr, np.array([math.log(proxy[b]["random"]["Bstar"]) for b in BINS])),
        "W_random": ols_line(med_lr, np.array([math.log(proxy[b]["random"]["W"]) for b in BINS])),
    }

    # ---- Part 3B: CM / Atkin-Morain full-twist scan summary ----
    cm_recs = cm_payload["recs"]
    cm_rows = []
    for rec in cm_recs:
        r = rec["r"]
        cr = dict(r=r, bin=rec["bin"], bmin=rec["bmin"], nreps=rec["nreps"])
        for H in HS:
            c = rec["frontier"].get(str(H))
            cr[f"B{H}"] = c[3] if c else None
        for kap in KAPPAS:
            c = rec["cm"][str(kap)]
            D, t, v, B = c
            cr[f"cm{kap}"] = (cm_cost(r, kap, D, HT[D], B, Ds), D, HT[D], t, v, r + 1 + t, B)
        cm_rows.append(cr)

    cm_bins = {}
    for b in BINS:
        br = [x for x in cm_rows if x["bin"] == b]
        e = dict(
            n=len(br),
            median_r=med([x["r"] for x in br]),
            median_bmin=med([x["bmin"] for x in br]),
            median_nreps=med([x["nreps"] for x in br]),
        )
        for H in HS:
            vals = [x[f"B{H}"] for x in br if x[f"B{H}"] is not None]
            e[f"B{H}"] = dict(n=len(vals), median=med(vals), ci=boot_ci(vals) if len(vals) > 3 else None)
        for kap in KAPPAS:
            vals = [x[f"cm{kap}"][0] for x in br]
            e[f"Wcm{kap}"] = dict(
                median=med(vals),
                ci=boot_ci(vals),
                Bstar_median=med([x[f"cm{kap}"][6] for x in br]),
                h_median=med([x[f"cm{kap}"][2] for x in br]),
                D_median=med([x[f"cm{kap}"][1] for x in br]),
            )
        e["W_random_proxy"] = proxy[b]["random"]["W"]
        # Break-even kappa* via log-linear interpolation between adjacent kappas
        w_rand = e["W_random_proxy"]
        kstar = None
        for k1, k2 in zip(KAPPAS[:-1], KAPPAS[1:]):
            w1, w2 = e[f"Wcm{k1}"]["median"], e[f"Wcm{k2}"]["median"]
            if w1 <= w_rand <= w2:
                frac = (math.log(w_rand) - math.log(w1)) / (math.log(w2) - math.log(w1))
                kstar = float(math.exp(math.log(k1) + frac * (math.log(k2) - math.log(k1))))
                break
        e["breakeven_kappa"] = kstar
        cm_bins[b] = e

    # CM per-prime log-log slopes with 95% bootstrap CIs
    xs_cm = [math.log(x["r"]) for x in cm_rows]
    cm_slopes = {}
    for name, ys in (
        ("slope_log_Wcm1_vs_log_r", [math.log(x["cm1"][0]) for x in cm_rows]),
        ("slope_log_Wcm10_vs_log_r", [math.log(x["cm10"][0]) for x in cm_rows]),
        ("slope_log_Wcm100_vs_log_r", [math.log(x["cm100"][0]) for x in cm_rows]),
        ("slope_log_B128_vs_log_r", [math.log(x["B128"]) for x in cm_rows]),
        ("slope_log_B1_vs_log_r", [math.log(x["B1"]) for x in cm_rows if x["B1"] is not None]),
    ):
        xs_use = [math.log(x["r"]) for x in cm_rows if x["B1"] is not None] if name == "slope_log_B1_vs_log_r" else xs_cm
        n = len(xs_use)
        mx, my = sum(xs_use) / n, sum(ys) / n
        sl = sum((x - mx) * (y - my) for x, y in zip(xs_use, ys)) / sum((x - mx) ** 2 for x in xs_use)
        rr = random.Random(5)
        sb = []
        for _ in range(2000):
            idx = [rr.randrange(n) for _ in range(n)]
            xb = [xs_use[i] for i in idx]
            yb = [ys[i] for i in idx]
            mxb, myb = sum(xb) / n, sum(yb) / n
            den = sum((x - mxb) ** 2 for x in xb)
            if den > 0:
                sb.append(sum((x - mxb) * (y - myb) for x, y in zip(xb, yb)) / den)
        sb.sort()
        cm_slopes[name] = dict(slope=float(sl), ci=[float(sb[int(0.025 * len(sb))]), float(sb[int(0.975 * len(sb))])])

    # Check how often winning D <= 1000 and max winning D
    win_D_k1 = [x["cm1"][1] for x in cm_rows]
    win_D_k100 = [x["cm100"][1] for x in cm_rows]
    cm_meta = dict(
        n_primes=len(cm_rows),
        n_discriminants_h128=len(HT),
        total_ordinary_reps=sum(x["nreps"] for x in cm_rows),
        k1_frac_D_le_1000=sum(d <= 1000 for d in win_D_k1) / len(win_D_k1),
        k1_max_D=max(win_D_k1),
        k100_max_D=max(win_D_k100),
        h1_curves_constructed=len(cm_payload["h1_curves"]),
    )

    summary = dict(
        bins_bmin=bins_bmin,
        safe=safe_summary,
        fits=fits,
        rates=rates,
        hk_16_19=hk_summary,
        proxy=proxy,
        proxy_slopes=proxy_slopes,
        cm=dict(meta=cm_meta, bins=cm_bins, slopes=cm_slopes),
    )
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=1))
    print(f"Done Step 4 in {time.time()-t0:.2f}s -> summary.json & census_data.z85")
    print("\n=== FITS ===")
    print(json.dumps(fits, indent=2))
    print("\n=== HURWITZ-KRONECKER 16-19b ===")
    for B in (50, 100, 500, 1000, 5000, 20000):
        print(f"B={B:5d}:", {k: round(v, 5) for k, v in hk_summary[str(B)].items()})
    print("\n=== POOLED RATES ===")
    for B in (50, 500, 5000, 20000):
        p = rates[str(B)]["pooled"]
        print(f"B={B:5d}: unif={p['uniform']:.5f} rand={p['random']:.5f} ratio={p['ratio']:.4f} CI={[round(z,4) for z in p['ratio_ci']]}")
    print("\n=== CM TABLE ===")
    for b in BINS:
        e = cm_bins[b]
        print(f"{b:5s} Bmin={e['median_bmin']:4.1f} B1={e['B1']['median']:8.1f} B8={e['B8']['median']:6.1f} "
              f"B32={e['B32']['median']:5.1f} B128={e['B128']['median']:5.1f} "
              f"Wcm={[round(e[f'Wcm{k}']['median']) for k in KAPPAS]} "
              f"Wrand={round(e['W_random_proxy'])} k*={None if e['breakeven_kappa'] is None else round(e['breakeven_kappa'],1)}")
    print("\n=== CM SLOPES ===")
    print(json.dumps(cm_slopes, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""T-1907 analysis: variance decomposition of A_eff under index+1 escape and
pre-solve predictor validation (Spearman rho vs threshold 0.6, bootstrap CI).
Stdlib only. Final line: ECDLP_RESULT_JSON ..."""
import json, glob, math, random

def spearman(xs, ys):
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        rk = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            r = (i + j) / 2.0 + 1
            for k2 in range(i, j + 1):
                rk[order[k2]] = r
            i = j + 1
        return rk
    rx, ry = ranks(xs), ranks(ys)
    n = len(xs)
    mx = sum(rx) / n; my = sum(ry) / n
    sxx = sum((a - mx) ** 2 for a in rx); syy = sum((a - my) ** 2 for a in ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    if sxx == 0 or syy == 0:
        return 0.0
    return sxy / math.sqrt(sxx * syy)

def main():
    rows = []
    for f in sorted(glob.glob("rows_*.jsonl")):
        bits = f.split("_")[1]
        curve = int(f.split("_")[2].split(".")[0])
        for line in open(f):
            d = json.loads(line)
            if not d.get("ok"):
                continue
            d["bits"] = bits
            d["curve"] = curve
            d["J"] = 64
            rows.append(d)
    out = {"n_instances": len(rows), "sizes": {}}
    for bits in ("44", "48"):
        sel = [r for r in rows if r["bits"] == bits]
        if not sel:
            continue
        J = sel[0]["J"]
        for r in sel:
            r["Aeff"] = r["adds"] / (J * max(r["lag2"], 1))
            pr = r["PROBE"]
            r["rate15"] = pr["pA15_esc"] / 32768.0        # pooled first-2^15 escape rate (8 probes)
            r["rateF"] = pr["pAF_esc"] / (8 * 65536.0)    # full-probe escape rate
            r["l4F"] = pr["pAF_l4"]
            r["qrateF"] = pr["pBF_esc"] / (2 * 65536.0)   # fresh-target arm
            r["adjEq"] = pr["adjEq"]
        aeffs = [r["Aeff"] for r in sel]
        mean = sum(aeffs) / len(aeffs)
        # variance components: between-curve vs within-curve (one-way ANOVA)
        by = {}
        for r in sel:
            by.setdefault(r["curve"], []).append(r["Aeff"])
        gmean = mean
        ssb = sum(len(v) * (sum(v) / len(v) - gmean) ** 2 for v in by.values())
        ssw = sum((x - sum(v) / len(v)) ** 2 for v in by.values() for x in v)
        sst = ssb + ssw
        var_between = ssb / sst if sst else 0.0
        # predictors
        preds = {
            "rate15_first2pow15": [r["rate15"] for r in sel],
            "rateF_fullprobe": [r["rateF"] for r in sel],
            "qrateF_freshtarget": [r["qrateF"] for r in sel],
            "adjEq": [float(r["adjEq"]) for r in sel],
        }
        pr = {}
        rng = random.Random(1907)
        for name, xs in preds.items():
            if len(set(xs)) < 2:
                pr[name] = {"spearman": None, "ci95": None,
                            "predictive_rho_ge_0.6": False,
                            "note": "degenerate (constant predictor)"}
                continue
            rho = spearman(xs, aeffs)
            boots = []
            n = len(sel)
            for _ in range(2000):
                idx = [rng.randrange(n) for _ in range(n)]
                bxs = [xs[i] for i in idx]
                bys = [aeffs[i] for i in idx]
                if len(set(bxs)) < 2:
                    boots.append(rho)
                else:
                    boots.append(spearman(bxs, bys))
            boots.sort()
            pr[name] = {"spearman": round(rho, 4),
                        "ci95": [round(boots[int(0.025 * 2000)], 4), round(boots[int(0.975 * 2000) - 1], 4)],
                        "predictive_rho_ge_0.6": bool(rho >= 0.6 and boots[int(0.025 * 2000)] >= 0.6)}
        # per-curve means for transparency
        cm = {c: round(sum(v) / len(v), 3) for c, v in sorted(by.items())}
        srt = sorted(aeffs)
        q = lambda f: round(srt[min(len(srt) - 1, int(f * len(srt)))], 3)
        out["sizes"][bits] = {
            "n": len(sel), "Aeff_mean": round(mean, 4),
            "Aeff_minmax": [round(min(aeffs), 3), round(max(aeffs), 3)],
            "Aeff_quantiles_10_50_90": [q(0.1), q(0.5), q(0.9)],
            "var_between_curves_share": round(var_between, 4),
            "per_curve_mean_Aeff": cm,
            "predictors": pr,
        }
    # verdict: pre-registered criterion rho >= 0.6 with CI, or explicit refutation
    verdicts = {}
    for bits, s in out["sizes"].items():
        nondeg = {k: v for k, v in s["predictors"].items() if v["spearman"] is not None}
        best = max(nondeg.items(), key=lambda kv: kv[1]["spearman"]) if nondeg else ("none", {"spearman": 0.0, "ci95": [0, 0]})
        act = [v for v in s["predictors"].values() if v["spearman"] is not None]
        refuted = all(not v["predictive_rho_ge_0.6"] for v in act)
        ci_excl_06 = all(v["ci95"][1] < 0.6 for v in act)
        verdicts[bits] = {"best_predictor": best[0], "best_spearman": best[1]["spearman"],
                          "best_ci": best[1]["ci95"],
                          "refuted": refuted, "ci_excludes_0.6": ci_excl_06}
    out["verdict"] = verdicts
    out["consequence"] = ("predictable: flag bad tables pre-solve"
                          if all(v["best_spearman"] >= 0.6 for v in verdicts.values())
                          else ("refuted: instance A_eff under index+1 escape is not predictable "
                                "from <=65536-step probes or adjacent-entry table statistics; "
                                "noise/late-entry dominated -> prefer random-different escape at small J")
                          if all(v["ci_excludes_0.6"] for v in verdicts.values())
                          else "inconclusive: neither validated nor refuted at 0.6")
    print(json.dumps(out, indent=1, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(
        {"ok": True, "n_instances": out["n_instances"],
         "verdict": out["verdict"], "consequence": out["consequence"]}, sort_keys=True))

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""T-1907 verifier: recomputes the variance decomposition and predictor
validation from the packed 280-instance grid (std lib only, < 120 s).
Final line: ECDLP_RESULT_JSON ..."""
import json, math, os, random, base64, gzip

HERE = os.path.dirname(os.path.abspath(__file__))

def spearman(xs, ys):
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        rk = [0.0]*len(v); i = 0
        while i < len(order):
            j = i
            while j+1 < len(order) and v[order[j+1]] == v[order[i]]: j += 1
            r = (i+j)/2.0+1
            for k2 in range(i, j+1): rk[order[k2]] = r
            i = j+1
        return rk
    rx, ry = ranks(xs), ranks(ys)
    n = len(xs); mx = sum(rx)/n; my = sum(ry)/n
    sxx = sum((a-mx)**2 for a in rx); syy = sum((a-my)**2 for a in ry)
    sxy = sum((a-mx)*(b-my) for a, b in zip(rx, ry))
    return sxy/math.sqrt(sxx*syy) if sxx and syy else 0.0

def main():
    rows = json.loads(gzip.decompress(base64.b64decode(
        base64.b64decode(open(os.path.join(HERE, "rows_t1907.b64gz")).read()))))
    J = 64
    out = {"n": len(rows), "sizes": {}}
    all_ok = len(rows) == 280
    for bits in ("44", "48"):
        sel = [r for r in rows if r["bits"] == bits]
        for r in sel:
            r["Aeff"] = r["adds"]/(J*max(r["lag2"], 1))
            p = r["PROBE"]
            r["rate15"] = p["pA15_esc"]/32768.0
            r["rateF"] = p["pAF_esc"]/(8*65536.0)
            r["qrateF"] = p["pBF_esc"]/(2*65536.0)
        aeffs = [r["Aeff"] for r in sel]
        by = {}
        for r in sel: by.setdefault(r["curve"], []).append(r["Aeff"])
        gm = sum(aeffs)/len(aeffs)
        ssb = sum(len(v)*(sum(v)/len(v)-gm)**2 for v in by.values())
        sst = sum((x-gm)**2 for x in aeffs)
        preds = {"qrateF": [r["qrateF"] for r in sel],
                 "rate15": [r["rate15"] for r in sel],
                 "rateF": [r["rateF"] for r in sel]}
        res = {}
        rng = random.Random(1907)
        for name, xs in preds.items():
            rho = spearman(xs, aeffs)
            boots = []
            n = len(sel)
            for _ in range(2000):
                idx = [rng.randrange(n) for _ in range(n)]
                boots.append(spearman([xs[i] for i in idx], [aeffs[i] for i in idx]))
            boots.sort()
            res[name] = {"rho": round(rho, 4),
                         "ci": [round(boots[50], 4), round(boots[1949], 4)],
                         "ge06": bool(rho >= 0.6 and boots[50] >= 0.6)}
        srt = sorted(aeffs)
        out["sizes"][bits] = {"n": len(sel), "mean": round(gm, 4),
            "q10": round(srt[int(0.1*len(srt))], 3), "med": round(srt[len(srt)//2], 3),
            "q90": round(srt[int(0.9*len(srt))], 3),
            "minmax": [round(min(aeffs), 3), round(max(aeffs), 3)],
            "between_curve_share": round(ssb/sst if sst else 0, 4),
            "predictors": res}
    best44 = max(out["sizes"]["44"]["predictors"].values(), key=lambda v: v["rho"])
    best48 = max(out["sizes"]["48"]["predictors"].values(), key=lambda v: v["rho"])
    refuted = best44["ci"][1] < 0.6 and best48["ci"][1] < 0.6
    out["refuted_predictability"] = refuted
    out["consequence"] = ("prefer random-different escape at small J" if refuted else "predictable")
    print(json.dumps(out, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps({
        "n_instances": len(rows),
        "refuted": refuted,
        "best_rho_44": best44["rho"], "best_rho_48": best48["rho"],
        "consequence": out["consequence"]}, sort_keys=True))

if __name__ == "__main__":
    main()

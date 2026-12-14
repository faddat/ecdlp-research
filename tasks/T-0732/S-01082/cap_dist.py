"""Capacity distribution of G6 class-rho walks and the implied ensemble hit rate (T-0732)."""
import json, math, random, statistics, sys, time
import g6, g6_hit

def capacity_from(cfg, seed, cap=4000000):
    p, r, P = cfg["p"], cfg["r"], cfg["P"]
    canon = g6_hit.canon_factory(p, r, cfg["beta"], cfg["betasq"], cfg["lam"])
    tab = cfg["steps"]; ntab = len(tab)
    rng = random.Random(seed)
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

def main():
    nwalks = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    out = {"nwalks": nwalks, "curves": {}}
    for bits in (36, 40):
        cfg, N = g6_hit.cfg_for(bits)
        sn = math.isqrt(N)
        caps = []
        t0 = time.time()
        for w in range(nwalks):
            caps.append(capacity_from(cfg, 500000 + 7919 * w + bits))
        ln = [math.log(c) for c in caps]
        rec = {"N": N, "sqrtN": sn, "n": len(caps),
               "median": statistics.median(caps), "mean": statistics.fmean(caps),
               "min": min(caps), "max": max(caps),
               "median_over_sqrtN": round(statistics.median(caps) / sn, 4),
               "mean_over_sqrtN": round(statistics.fmean(caps) / sn, 4),
               "ln_mean": statistics.fmean(ln), "ln_sd": statistics.pstdev(ln),
               "seconds": round(time.time() - t0, 1), "caps": caps}
        out["curves"][str(bits)] = rec
        print(json.dumps({k: rec[k] for k in ("N","sqrtN","n","median","mean","min","max",
                                              "median_over_sqrtN","mean_over_sqrtN","ln_sd")}), flush=True)
    # ensemble hit-rate prediction vs the measured rates of g6_hit_results.json
    try:
        meas = json.load(open("g6_hit_results.json"))
        cells = {(c["bits"], round(c["ratio"], 4)): c for c in meas["cells"]}
    except Exception:
        cells = {}
    comp = {}
    for bits in (36, 40):
        rec = out["curves"][str(bits)]
        caps = rec["caps"]; N = rec["N"]; sn = rec["sqrtN"]
        rows = []
        for ratio in (0.5, 1, 2, 4, 8):
            D = ratio * sn
            ens = statistics.fmean(1 - (1 - D / N) ** T for T in caps)
            med = 1 - (1 - D / N) ** rec["median"]
            m = cells.get((bits, round(ratio, 4)))
            rows.append({"ratio": ratio,
                         "p_ensemble": round(ens, 4),
                         "p_median_capacity": round(med, 4),
                         "p_measured": m["hit_rate"] if m else None,
                         "trials": m["trials"] if m else None})
        comp[str(bits)] = rows
        for r in rows:
            print(json.dumps({"bits": bits, **r}), flush=True)
    out["comparison"] = comp
    json.dump(out, open("cap_dist_results.json", "w"), indent=1)
    print("wrote cap_dist_results.json")

if __name__ == "__main__":
    main()

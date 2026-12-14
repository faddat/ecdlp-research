import json, math, random, sys
def stats(res, seed=3, boots=500):
    out = []
    rng = random.Random(seed)
    for c in res["cells"]:
        cv = res["curves"][c["curve"]]; sq = math.sqrt(cv["r"]); caps = [x / sq for x in c["caps"]]
        n = len(caps)
        short = sum(1 for x in caps if x < 0.1) / n
        med = caps[n // 2]
        def q(v, f): return v[int(f * (len(v) - 1))]
        bm = []; bs = []
        for _ in range(boots):
            s = sorted(caps[rng.randrange(n)] for _ in range(n))
            bm.append(s[n // 2]); bs.append(sum(1 for x in s if x < 0.1) / n)
        bm.sort(); bs.sort()
        out.append({"bits": cv["bits"], "L": c["L"], "lookahead": c["lookahead"], "n": n, "median": round(med, 4), "median_ci": [round(q(bm, .025), 4), round(q(bm, .975), 4)],
                    "short_frac": round(short, 3), "short_ci": [round(q(bs, .025), 3), round(q(bs, .975), 3)], "mean": round(sum(caps) / n, 4), "p90": round(q(caps, .9), 4)})
    return out
if __name__ == "__main__":
    res = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "results.json"))
    st = stats(res)
    json.dump(st, open("stats.json", "w"), indent=1)
    for s in st: print(s["bits"], s["L"], "LA" if s["lookahead"] else "no", s["median"], s["median_ci"], s["short_frac"], s["short_ci"], s["mean"])

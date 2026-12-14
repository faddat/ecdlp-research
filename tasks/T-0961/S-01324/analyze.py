import json, math
def wilson(k, n, z=1.96):
    ph = k / n; d = 1 + z * z / n; c = ph + z * z / (2 * n); w = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)); return (max(0.0, (c - w) / d), min(1.0, (c + w) / d))
def build(R):
    from collections import defaultdict
    d = defaultdict(list)
    for x in R['results']: d[(x['bits'], x['l'])].append((x['m'], x['ok'], x['n']))
    out = {}
    for (bits, l), v in sorted(d.items()):
        v.sort(); star = next(((m, ok, n) for m, ok, n in v if ok / n >= 0.9), None)
        out[f"{bits},{l}"] = dict(cells=v, ref=bits / l, mstar=(star[0] if star else None), mstar_rate=(star[1] / star[2] if star else None),
                                   mstar_ci=(wilson(star[1], star[2]) if star else None), ratio=(star[0] / (bits / l) if star else None),
                                   last_rate=v[-1][1] / v[-1][2])
    return out
if __name__ == "__main__":
    R = json.load(open("results.json")); A = build(R); json.dump(A, open("analysis.json", "w"), indent=1)
    for k, v in A.items(): print(k, round(v['ref'], 1), v['mstar'], v['ratio'] and round(v['ratio'], 2), round(v['last_rate'], 2))

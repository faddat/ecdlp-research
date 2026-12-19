import json, math, random, statistics, collections
d = json.load(open("data.json"))
rows = d["rows"]  # idx,ci,A,J,emode,additions,period2,escapes,dp,restarts,verified,k_ok
curves = d["curves"]  # ci -> r
cells = collections.defaultdict(list)
for r in rows:
    cells[(r[4], r[2], r[3])].append(r)
out = {"cells": {}, "ratio": {}, "det_J64": {}}
for (emode, A, J), rs in sorted(cells.items()):
    add = sum(r[5] for r in rs); p2 = sum(r[6] for r in rs)
    rate = p2 / add
    add_norm = [r[5] / math.sqrt(curves[str(r[1])] / A) for r in rs]
    cell = {"solves": len(rs), "verified": sum(r[10] for r in rs), "k_ok": sum(r[11] for r in rs),
            "additions": add, "period2": p2, "rate": round(rate, 7),
            "A_eff": round(1 / (J * rate), 3),
            "add_over_sqrt_r_over_A_mean": round(statistics.mean(add_norm), 3),
            "add_over_sqrt_r_over_A_median": round(statistics.median(add_norm), 3),
            "restarts": sum(r[9] for r in rs)}
    if emode == 1:
        out["cells"][f"A{A}_J{J}"] = cell
    else:
        out["det_J64"][f"A{A}"] = cell
# paired cluster bootstrap by instance idx, ratio of pooled rates A2/A6 per J (emode=1)
by = {}
for r in rows:
    if r[4] == 1:
        by.setdefault(r[0], {})[(r[2], r[3])] = r
idxs = sorted(by)
rng = random.Random(1649)
for J in (64, 256):
    def ratio(sample):
        a2 = sum(by[i][(2, J)][6] for i in sample); d2 = sum(by[i][(2, J)][5] for i in sample)
        a6 = sum(by[i][(6, J)][6] for i in sample); d6 = sum(by[i][(6, J)][5] for i in sample)
        return (a2 / d2) / (a6 / d6)
    point = ratio(idxs)
    boots = sorted(ratio([rng.choice(idxs) for _ in idxs]) for _ in range(2000))
    out["ratio"][f"J{J}"] = {"ratio": round(point, 4),
                             "ci95": [round(boots[50], 4), round(boots[1949], 4)],
                             "contains_3": boots[50] <= 3 <= boots[1949]}
print(json.dumps(out, indent=1, sort_keys=True))

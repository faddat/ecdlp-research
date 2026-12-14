import json, math, statistics

def main():
    d = json.load(open("g6_hit_results.json"))
    out = {"cells": d["cells"], "capacity": d["capacity"], "fits": {}}
    for bits in d["sizes"]:
        cap = d["capacity"][str(bits)]["capacity"]
        N = d["capacity"][str(bits)]["N"]
        sn = math.isqrt(N)
        cells = [c for c in d["cells"] if c["bits"] == bits]
        cells.sort(key=lambda c: c["ratio"])
        rows = []
        for c in cells:
            x = c["D"] / N
            p = c["hit_rate"]
            pred = 1 - math.exp(-cap * x)
            y = -math.log(1 - p) if p < 0.9995 else None
            rows.append({"ratio": c["ratio"], "D_over_sqrtN": c["D_over_sqrtN"], "D": c["D"],
                         "p_obs": p, "p_pred": round(pred, 4),
                         "T_eff_over_sqrtN": round((y * N / c["D"]) / sn, 3) if y is not None else None,
                         "walks": c["walks"], "verified": c["verified"]})
        xs = [c["D"] / N for c in cells if c["hit_rate"] < 0.9995]
        ys = [-math.log(1 - c["hit_rate"]) for c in cells if c["hit_rate"] < 0.9995]
        T_eff = sum(x * y for x, y in zip(xs, ys)) / sum(x * x for x in xs) if xs else None
        rmse = math.sqrt(sum((r["p_obs"] - r["p_pred"]) ** 2 for r in rows) / len(rows))
        out["fits"][str(bits)] = {"capacity": cap, "T_eff": T_eff,
                                  "T_eff_over_sqrtN": round(T_eff / sn, 3) if T_eff else None,
                                  "capacity_over_sqrtN": round(cap / sn, 3),
                                  "rmse_1minusexp": round(rmse, 4), "rows": rows}
        print("FIT", bits, json.dumps({k: out["fits"][str(bits)][k] for k in
              ("capacity", "T_eff_over_sqrtN", "capacity_over_sqrtN", "rmse_1minusexp")}))
        for r in rows:
            print("  ", json.dumps(r))
    # optimal D for the amortised accounting under the measured hit law
    best = {}
    for bits in d["sizes"]:
        cap = d["capacity"][str(bits)]["capacity"]; N = d["capacity"][str(bits)]["N"]
        for M in (1, 4, 16, 64):
            bestD = None; bestVal = -1
            for k in range(1, 400):
                D = k * N / 400 + 1                                # scan D/N in (0,1]
                P = 1 - math.exp(-cap * D / N)
                # target cost: expected steps until hit, capped at the walk length T
                hit_cost = min(N / D, cap) if P > 0 else cap
                val = M * P / (D + M * hit_cost)
                if val > bestVal: bestVal = val; bestD = D
            best[f"{bits}-M{M}"] = {"D_over_sqrtN": round(bestD / math.isqrt(N), 3), "value": bestVal}
    out["optimal_D"] = best
    print("OPTIMAL", json.dumps(best))
    json.dump(out, open("g6_hit_analysis.json", "w"), indent=1)

if __name__ == "__main__":
    main()

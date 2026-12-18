#!/usr/bin/env python3
"""Full R41.3 sweep. Writes g6_results_clean.json then prints summary."""
import json, random, sys
sys.path.insert(0, "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b")
import g6_clean as g

def main():
    rng = random.Random(20261219)
    out = []
    for k in (24, 26, 28):
        found = g.find_curve(k, rng)
        if not found:
            out.append({"k": k, "error": "no curve"}); continue
        p, b, r = found
        beta, lam = g.setup(p, b, r, rng)
        P = g.rand_point(p, b, rng)
        n = rng.randrange(1, r)
        Q = g.pmul(n, P, p, b)
        assert g.pmul(r, P, p, b) is None
        g.PgGlobals['P'] = P; g.PgGlobals['Q'] = Q
        print("curve k=%d p=%d b=%d r=%d lam=%d" % (k, p, b, r, lam), flush=True)
        STEPS = 300000
        for J in (16, 32, 64):
            for seed in (1, 2):
                for kind in ('g2', 'g6', 'g2r', 'g6r'):
                    rg = random.Random(9000 + 100 * seed + J + hash(kind) % 53)
                    st, _ = g.walk(kind, p, b, r, lam, beta, J, STEPS, rg)
                    A = 2 if kind in ('g2', 'g2r') else 6
                    tot = sum(st['units'].values())
                    out.append({
                        "k": k, "J": J, "kind": kind, "seed": seed,
                        "adds": st['adds'],
                        "lags": {str(kk): vv for kk, vv in sorted(st['lags'].items())},
                        "escapes": st['escapes'],
                        "unit_freq": {str(kk): round(vv / tot, 4) for kk, vv in st['units'].items()},
                        "rate_lag2": round(st['lags'].get(2, 0) / st['adds'], 10),
                        "pred_1_AJ": round(1 / (A * J), 10),
                        "p": p, "b": b, "r": r, "lam": lam, "beta": beta,
                        "n": n,
                    })
            print("  J=%d done" % J, flush=True)
    with open("g6_results_clean.json", "w") as f:
        json.dump(out, f, indent=1)
    # summary
    from collections import defaultdict
    pool = defaultdict(lambda: [0, 0])
    for row in out:
        if "rate_lag2" not in row: continue
        key = (row["kind"], row["J"])
        pool[key][0] += row["lags"].get("2", 0)
        pool[key][1] += row["adds"]
    print("=== pooled ===")
    ratios = {}
    for J in (16, 32, 64):
        r2 = pool[('g2r', J)][0] / pool[('g2r', J)][1]
        r6 = pool[('g6r', J)][0] / pool[('g6r', J)][1]
        ratios[J] = r2 / r6 if r6 else None
        for kind in ('g2', 'g6', 'g2r', 'g6r'):
            c, adds = pool[(kind, J)]
            A = 2 if kind in ('g2', 'g2r') else 6
            rate = c / adds
            print(f"{kind} J={J}: rate={rate:.3e} pred={1/(A*J):.3e} ratio_to_pred={rate*A*J:.3f}")
        print(f"J={J}: ratio g2r/g6r = {ratios[J]:.4f} (prediction: 3)")

if __name__ == "__main__":
    main()

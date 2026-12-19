#!/usr/bin/env python3
"""Collapse-mode census across canonicalizer variants (T-0104 lease work).

For each variant (g2, g6: geometric/lexicographic canonicalizers; g2h, g6h:
hash-based deterministic representatives) measure the collapsed-run fraction
(rate(2) > 0.1 marks a collapsed run) over many seeds at J=64 and J=128 on
certified j=0 curves. Falsifiable prediction: geometric/lexicographic
canonicalizers collapse frequently; hash-based representatives preserve unit
entropy and do not collapse (rate(2) ~ 1/(A*J)).
Prints one JSON line at the end.
"""
import json, random, sys
sys.path.insert(0, "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b")
import g6_clean as g

def main():
    rng = random.Random(424242)
    p, b, r = g.find_curve(24, rng)
    beta, lam = g.setup(p, b, r, rng)
    P = g.rand_point(p, b, rng)
    Q = g.pmul(rng.randrange(1, r), P, p, b)
    g.PgGlobals['P'] = P
    g.PgGlobals['Q'] = Q
    STEPS = 120000
    SEEDS = 8
    rows = []
    for kind in ('g2', 'g6', 'g2h', 'g6h'):
        for J in (64, 128):
            for seed in range(SEEDS):
                rg = random.Random(500000 + 1000 * J + seed)
                st, _ = g.walk(kind, p, b, r, lam, beta, J, STEPS, rg)
                rate2 = st['lags'].get(2, 0) / st['adds']
                A = 2 if kind in ('g2', 'g2h') else 6
                rows.append({
                    "kind": kind, "J": J, "seed": seed,
                    "rate2": round(rate2, 6),
                    "c1": round(2 * J * rate2, 3),
                    "collapsed": bool(rate2 > 0.1),
                    "escapes": st['escapes'],
                    "pred_rate2": round(1.0 / (A * J), 8),
                })
    summary = {}
    for kind in ('g2', 'g6', 'g2h', 'g6h'):
        rr = [x for x in rows if x['kind'] == kind]
        collapsed = sum(1 for x in rr if x['collapsed'])
        healthy = [x for x in rr if not x['collapsed']]
        hm = sum(x['escapes'] for x in healthy) / max(1, sum(x['escapes'] + 1 for x in healthy))
        summary[kind] = {
            "runs": len(rr), "collapsed_runs": collapsed,
            "collapse_fraction": round(collapsed / len(rr), 3),
            "healthy_c1_median": round(sorted(x['c1'] for x in healthy)[len(healthy) // 2], 3) if healthy else None,
        }
    final = {"p": p, "b": b, "r": r, "steps": STEPS, "seeds": SEEDS,
             "summary": summary, "rows": rows}
    print(json.dumps(final))
    with open("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/collapse_census.json", "w") as f:
        json.dump(final, f, indent=1)

if __name__ == "__main__":
    main()

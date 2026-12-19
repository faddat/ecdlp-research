#!/usr/bin/env python3
"""T-1753: negation-canonical walk cycle constants c_1, c_2 and odd-lag census.

Uses g6_clean.walk('g2', ...) (negation map, orbit-canonicalized) on a
certified 24-bit prime-order j=0 curve, extended state restoration checks.
Prints one JSON line at the end. Deterministic stdlib only.
"""
import json, random, sys
sys.path.insert(0, "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b")
import g6_clean as g

def run_J(J, p, b, r, lam, beta, steps, seed):
    rng = random.Random(seed)
    st, _ = g.walk('g2', p, b, r, lam, beta, J, steps, rng)
    lags = st['lags']
    rate2 = lags.get(2, 0) / st['adds']
    rate4 = lags.get(4, 0) / st['adds']
    odd = sum(v for k, v in lags.items() if k % 2 == 1)
    return {
        "J": J, "adds": st['adds'], "escapes": st['escapes'],
        "lags": {str(k): v for k, v in sorted(lags.items())},
        "c1": round(2 * J * rate2, 4),
        "c2": round(2 * J * J * rate4, 4),
        "odd_lag_events": odd,
        "rate2": rate2, "rate4": rate4,
    }

def main():
    rng = random.Random(1753)
    p, b, r = g.find_curve(24, rng)
    beta, lam = g.setup(p, b, r, rng)
    P = g.rand_point(p, b, rng)
    Q = g.pmul(rng.randrange(1, r), P, p, b)
    g.PgGlobals['P'] = P
    g.PgGlobals['Q'] = Q
    STEPS = 3000000
    rows = []
    for J in (64, 128):
        rows.append(run_J(J, p, b, r, lam, beta, STEPS, seed=1753 + J))
        rows.append(run_J(J, p, b, r, lam, beta, STEPS, seed=991 + J))
    total_adds = sum(x['adds'] for x in rows)
    total_odd = sum(x['odd_lag_events'] for x in rows)
    out = {
        "task": "T-1753", "p": p, "b": b, "r": r,
        "steps_per_run": STEPS, "rows": rows,
        "total_adds": total_adds, "total_odd_lag_events": total_odd,
        "note": "reduced-scale run; 1e8-addition criterion not reached in this lease",
    }
    print(json.dumps(out))
    with open("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/t1753_results.json", "w") as f:
        json.dump(out, f, indent=1)

if __name__ == "__main__":
    main()

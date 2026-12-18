#!/usr/bin/env python3
"""Analyze combined clean-sweep results."""
import json, glob, math, statistics
from collections import defaultdict

rows = []
for fn in glob.glob("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/g6_results_clean_*.json"):
    rows.extend(json.load(open(fn)))

print("cells:", len([r for r in rows if 'rate_lag2' in r]))
pool = defaultdict(lambda: defaultdict(lambda: [0, 0]))  # (kind,J) -> per-k -> [cnt,adds]
for r in rows:
    if "rate_lag2" not in r: continue
    c = pool[(r["kind"], r["J"])][r["k"]]
    c[0] += r["lags"].get("2", 0); c[1] += r["adds"]

print("\n=== rates by kind, J, k ===")
for (kind, J), d in sorted(pool.items()):
    for k, (c, adds) in sorted(d.items()):
        A = 2 if kind in ('g2', 'g2r') else 6
        rate = c / adds
        print(f"{kind} J={J} k={k}: lag2={c} adds={adds} rate={rate:.3e} pred={1/(A*J):.3e} x{rate*A*J:.3f}")

print("\n=== pooled ratios per J and k ===")
for J in (16, 32, 64):
    for k in (24, 26, 28):
        try:
            r2 = pool[('g2r', J)][k][0] / pool[('g2r', J)][k][1]
            r6 = pool[('g6r', J)][k][0] / pool[('g6r', J)][k][1]
            print(f"J={J} k={k}: ratio g2r/g6r = {r2/r6:.4f} (pred 3)")
        except KeyError: pass

print("\n=== canonical walks (g2, g6) ===")
for (kind, J), d in sorted(pool.items()):
    if kind not in ('g2', 'g6'): continue
    for k, (c, adds) in sorted(d.items()):
        A = 2 if kind == 'g2' else 6
        rate = c / adds
        # effective A implied by rate = 1/(A_eff*J)
        print(f"{kind} J={J} k={k}: rate={rate:.3e} -> A_eff = {1/(rate*J):.2f} (|Aut|={A})")

# unit distributions for canonical walks (pooled per kind)
uf = defaultdict(lambda: defaultdict(float))
nf = defaultdict(int)
for r in rows:
    if "rate_lag2" not in r or r["kind"] not in ('g2', 'g6'): continue
    nf[(r["kind"])] += 1
    for u, f in r["unit_freq"].items(): uf[r["kind"]][u] += f
for kind in uf:
    print(f"\n{kind} mean unit freq over {nf[kind]} cells:", {u: round(f/nf[kind],3) for u,f in sorted(uf[kind].items())})

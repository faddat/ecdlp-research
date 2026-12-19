#!/usr/bin/env python3
"""T-1658 (R54) driver: DP-density constant sweep for the order-6 class walk.

Paired design: for each (size, c0) cell the SAME instances (targets, jump-table
seed, walker start stream) are used; only DB (hence trail cap) differs.
Every solve's planted scalar is verified in-engine ([k]P == Q, hard fail if not)
and re-verified in Python by the verifier script.
"""
import json, math, random, subprocess, sys, time

BASE = "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/"

def ec_mul(k, P, p):
    R = None; Q = P
    while k:
        if k & 1: R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p); k >>= 1
    return R

def ec_add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if P != Q:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    else:
        lam = ((3 * x1 * x1) * pow(2 * y1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def tonelli(n, p):
    n %= p
    if n == 0: return 0
    if pow(n, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3:
        y = pow(n, (p + 1) // 4, p)
        return y if y * y % p == n else None
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m = s; c = pow(z, q, p); t = pow(n, q, p); y = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 0; t2 = t
        while t2 != 1: t2 = t2 * t2 % p; i += 1
        b2 = pow(c, 1 << (m - i - 1), p)
        m = i; c = b2 * b2 % p; t = t * c % p; y = y * b2 % p
    return y

def get_generator(p, b, r, rng):
    for _ in range(100):
        x = rng.randrange(2, p)
        rhs = (x*x*x + b) % p
        y = tonelli(rhs, p)
        if y is None or y * y % p != rhs:
            continue
        P = (x, y)
        if ec_mul(r, P, p) is None:
            return P
    raise RuntimeError("no generator")

def main():
    lines = open(BASE + "ecdlp_r54_curves.json").read().split("\n")
    curves = None
    for l in lines:
        if l.startswith("CURVES: "):
            curves = json.loads(l[len("CURVES: "):])
    # curves: {"40": [ {p,b,r,k,c}, ... ], ...}
    rng = random.Random(0x1658)
    n_per_cell = 204
    c0s = [800, 1600, 3200, 6400]
    sizes = [40, 44, 48]
    if len(sys.argv) > 2:
        sizes = [int(sys.argv[1])]
        c0s = [int(sys.argv[2])]
    import os
    records = []
    if os.path.exists(BASE + "ecdlp_r54_records.json"):
        records = json.load(open(BASE + "ecdlp_r54_records.json"))
    done_cells = {}
    for x in records:
        key = (x["k"], x["c0"])
        done_cells.setdefault(key, 0)
        done_cells[key] += 1
    t0 = time.time()
    for k in sizes:
        cl = curves[str(k)]
        ncurves = len(cl)
        per_curve = n_per_cell // ncurves
        # instance set (paired across c0)
        insts = []
        for ci, cur in enumerate(cl):
            p, b, r = cur["p"], cur["b"], cur["r"]
            P = get_generator(p, b, r, rng)
            for j in range(per_curve):
                n = rng.randrange(1, r)
                Q = ec_mul(n, P, p)
                insts.append({"p": p, "b": b, "r": r, "k": k, "P": list(P),
                              "Q": list(Q), "n": n, "inst_id": f"{k}:{ci}:{j}"})
        print(f"size {k}: {len(insts)} instances ready ({time.time()-t0:.0f}s)", flush=True)
        for c0 in c0s:
            if done_cells.get((k, c0), 0) >= n_per_cell:
                print(f"cell k={k} c0={c0}: already done, skipping", flush=True)
                continue
            db = round(math.log2(math.sqrt(r / 6) / c0))  # r varies per instance; use last r (same size, close enough)? use per-instance in engine
            for inst in insts:
                r = inst["r"]
                dbi = round(math.log2(math.sqrt(r / 6) / c0))
                capf = 8
                censor = int(30 * math.sqrt(r / 6))
                seed = 0x5EED1658 ^ (hash(inst["inst_id"]) & 0xFFFFFFFF)
                inp = f"{inst['p']} {inst['b']} {inst['P'][0]} {inst['P'][1]} {inst['Q'][0]} {inst['Q'][1]} {r} {dbi} 16 256 {capf} {censor} {seed} 1\n"
                try:
                    out = subprocess.run([BASE + "r54_walk"], input=inp, capture_output=True, text=True, timeout=900)
                except subprocess.TimeoutExpired:
                    records.append({"inst_id": inst["inst_id"], "k": k, "c0": c0, "db": dbi,
                                    "solved": False, "k_sol": None, "adds": censor, "cap_events": 0,
                                    "cyc": [0,0,0], "escapes": 0, "n": inst["n"], "r": r,
                                    "p": inst["p"], "b": inst["b"], "P": inst["P"], "Q": inst["Q"],
                                    "error": "timeout"})
                    continue
                line = out.stdout.strip().split("\n")[0]
                parts = line.split()
                if not parts:
                    print("ENGINE ERROR:", out.stderr[:200], "rc=", out.returncode, "inst", inst["inst_id"], flush=True)
                    records.append({"inst_id": inst["inst_id"], "k": k, "c0": c0, "db": dbi,
                                    "solved": False, "k_sol": None, "adds": censor, "cap_events": 0,
                                    "cyc": [0,0,0], "escapes": 0, "n": inst["n"], "r": r,
                                    "p": inst["p"], "b": inst["b"], "P": inst["P"], "Q": inst["Q"],
                                    "error": (out.stderr or "empty")[:100]})
                    continue
                if parts[0] == "SOLVE":
                    _, ii, kk, adds, cap_ev, cy2, cy3, cy4, esc = parts
                    ok_engine = True
                    sol = int(kk)
                else:
                    _, ii, _, adds, cap_ev, cy2, cy3, cy4, esc = parts
                    ok_engine = False; sol = None
                rec = {"inst_id": inst["inst_id"], "k": k, "c0": c0, "db": dbi,
                       "solved": ok_engine, "k_sol": sol, "adds": int(adds),
                       "cap_events": int(cap_ev), "cyc": [int(cy2), int(cy3), int(cy4)],
                       "escapes": int(esc), "n": inst["n"], "r": r,
                       "p": inst["p"], "b": inst["b"], "P": inst["P"], "Q": inst["Q"]}
                records.append(rec)
            costs = [x["adds"] / math.sqrt(x["r"] / 6) for x in records if x["c0"] == c0 and x["k"] == k]
            costs.sort()
            print(f"cell k={k} c0={c0}: n={len(costs)} solved={sum(1 for x in records if x['c0']==c0 and x['k']==k and x['solved'])} "
                  f"median={costs[len(costs)//2]:.3f} mean={sum(costs)/len(costs):.3f} ({time.time()-t0:.0f}s)", flush=True)
            with open(BASE + "ecdlp_r54_records.json", "w") as f:
                json.dump(records, f)
    with open(BASE + "ecdlp_r54_records.json", "w") as f:
        json.dump(records, f)
    print("FINAL:", json.dumps({"experiment": "T1658_dp_density", "records": len(records),
                                "cells": len(records) // n_per_cell}), flush=True)

main()

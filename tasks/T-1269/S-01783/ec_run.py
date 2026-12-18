#!/usr/bin/env python3
"""T-1269 part (ii): blind DP rho on prime-order curves with random vs oracle-spectrally-optimized vs Sidon step tables (driver, numpy)."""
import json, random, subprocess, math, sys, os, time
import numpy as np
from multiprocessing import Pool
import cyc_base as cb, specopt as so

NT, NR = 10, 40            # tables per (bits, s, arm), runs per table
BITS = (16, 20, 24); SS = (8, 16, 32)
NC = 4                     # curves per bit size

def curve(bits, ci):
    rng = random.Random(f"T1269-curve-{bits}-{ci}")
    E, P, r, _ = cb.make_curve(bits, "G2", rng)
    n = rng.randrange(2, r - 1)
    Q = E.mul(n, P)
    return E, P, r, n, Q

def rand_distinct(rng, r, s):
    S = set()
    while len(S) < s: S.add(rng.randrange(1, r))
    return sorted(S)

def greedy_sidon(rng, r, s):
    for _ in range(200):
        S = []; diffs = set(); fails = 0
        while len(S) < s and fails < 4000:
            c = rng.randrange(1, r); new = []; ok = True
            for a in S:
                d1, d2 = (c - a) % r, (a - c) % r
                if d1 in diffs or d2 in diffs or d1 == d2 or d1 in new or d2 in new: ok = False; break
                new += [d1, d2]
            if ok and c not in S: S.append(c); diffs.update(new); fails = 0
            else: fails += 1
        if len(S) == s: return sorted(S)
    return None

def write_table(path, E, P, r, Q, sa, sb):
    open(path, "w").write(f"{E.p} {E.a} {E.b} {r} {P[0]} {P[1]} {Q[0]} {Q[1]} {len(sa)}\n" + " ".join(map(str, sa)) + "\n" + " ".join(map(str, sb)) + "\n")

def run_rho(path, seed, dpb, nruns):
    out = subprocess.run(["./rho4", path, str(nruns), str(seed), str(dpb), "8"], capture_output=True, text=True).stdout
    rows = [json.loads(l) for l in out.splitlines()]
    return rows

def task(a):
    bits, s, t = a
    ci = t % NC
    E, P, r, n, Q = curve(bits, ci)
    rng = random.Random(f"T1269-{bits}-{s}-{t}")
    nrng = np.random.default_rng([1269, bits, s, t])
    dpb = max(2, round(math.log2(math.sqrt(r))) - 4)
    res = {"bits": bits, "s": s, "t": t, "ci": ci, "r": r, "arms": {}}
    # random table (blind-equivalent: c_j = sa_j + sb_j n is uniform)
    sa = [rng.randrange(r) for _ in range(s)]; sb = [rng.randrange(r) for _ in range(s)]
    c_rand = sorted((x + y * n) % r for x, y in zip(sa, sb))
    arms = {"rand": (sa, sb, c_rand)}
    S0 = rand_distinct(rng, r, s)
    if bits <= 20: rounds, cand = 40, 3000
    else: rounds, cand = 10, 600
    Sopt, lo = so.optimize_active(nrng, r, s, S0, rounds=rounds, cand=cand, frac=0.7)
    sbo = [rng.randrange(r) for _ in range(s)]
    # assign the optimised set to slots, adjust sa so that c_j = sa_j + sb_j n
    sao = [(c - y * n) % r for c, y in zip(Sopt, sbo)]
    arms["opt"] = (sao, sbo, Sopt)
    sid = greedy_sidon(rng, r, s)
    if sid:
        sbs = [rng.randrange(r) for _ in range(s)]
        sas = [(c - y * n) % r for c, y in zip(sid, sbs)]
        arms["sidon"] = (sas, sbs, sid)
    for arm, (xa, xb, cset) in arms.items():
        path = f"tab_{bits}_{s}_{t}_{arm}.txt"; write_table(path, E, P, r, Q, xa, xb)
        rows = run_rho(path, 1000 * t + s * 17 + bits, dpb, NR)
        os.remove(path)
        lam = so.lam_of(cset, r)
        assert all(x["ok"] == 1 for x in rows) and all(x["k"] == n for x in rows), (bits, s, t, arm)
        res["arms"][arm] = {"lam": round(lam, 5), "steps": [x["steps"] for x in rows], "c": cset if arm != "rand" else None}
    res["n"] = n; res["dpb"] = dpb
    return res

if __name__ == "__main__":
    t0 = time.time()
    REP = len(sys.argv) > 1 and sys.argv[1] == "rep"
    if REP: jobs = [(16, s, 100 + t) for s in (32, 16, 8) for t in range(40)]
    else: jobs = [(b, s, t) for b in (24, 20, 16) for s in (32, 16, 8) for t in range(NT)]
    out = []
    with Pool(6) as p:
        for r in p.imap_unordered(task, jobs, chunksize=1):
            out.append(r); print(r["bits"], r["s"], r["t"], {k: v["lam"] for k, v in r["arms"].items()}, round(time.time() - t0), flush=True)
    json.dump(out, open("ec_rep_raw.json" if REP else "ec_raw.json", "w"))
    print("done", round(time.time() - t0, 1))

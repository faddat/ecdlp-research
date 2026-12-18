#!/usr/bin/env python3
"""Local driver for T-1212: 100 instances per size x 6 policies, results saved in results.json (needs ./rho2)."""
import math, random, json, subprocess, time
from multiprocessing import Pool
import cyc_base as cb

SIZES = (24, 28, 32)
NSEED = 100
POLICIES = {  # name: (mode, walkers, restart factor k)
    "dp16_norestart": (0, 16, 0), "dp1_sequential_trails": (0, 1, 0),
    "dp16_restart_1": (1, 16, 1), "dp16_restart_2": (1, 16, 2), "dp16_restart_4": (1, 16, 4),
    "floyd_single_trail": (2, 1, 0),
}

def one(args):
    bits, idx = args
    rng = random.Random(f"T1212-{bits}-{idx}")
    E, P, r, _ = cb.make_curve(bits, "G2", rng)
    n = rng.randrange(1, r)
    Q = E.mul(n, P)
    dpb = max(4, round(math.log2(math.sqrt(r))) - 8)
    rec = {"bits": bits, "idx": idx, "p": E.p, "a": E.a, "b": E.b, "r": r, "P": P, "Q": Q, "dp_bits": dpb, "runs": {}}
    for name, (mode, W, k) in POLICIES.items():
        out = subprocess.run(["./rho2", str(E.p), str(E.a), str(E.b), str(r), str(P[0]), str(P[1]), str(Q[0]), str(Q[1]),
                              str(mode), str(W), str(dpb), str(k), str(7919 * idx + bits), str(idx + 1)],
                             capture_output=True, text=True, timeout=3600).stdout
        d = json.loads(out)
        kk = int(d["k"])
        d["ok_python"] = bool(E.mul(kk, P) == Q)
        rec["runs"][name] = d
    return rec

if __name__ == "__main__":
    t0 = time.time()
    with Pool(10) as pool:
        res = pool.map(one, [(b, i) for b in SIZES for i in range(NSEED)], chunksize=1)
    json.dump(res, open("results.json", "w"))
    print("instances", len(res), "all verified", all(v["ok_python"] for r in res for v in r["runs"].values()), "secs", round(time.time() - t0, 1))

#!/usr/bin/env python3
"""Local driver: generate random prime-order curves, run ./rho1 (C DP rho), verify in Python, save results.json."""
import sys, math, random, json, subprocess, time
from multiprocessing import Pool
import cyc_base as cb

SIZES = (36, 40, 44)
NINST = 200
W = 16

def one(args):
    bits, idx = args
    rng = random.Random(f"T1200-{bits}-{idx}")
    E, P, r, _ = cb.make_curve(bits, "G2", rng)
    n = rng.randrange(1, r)
    Q = E.mul(n, P)
    dpb = max(6, round(math.log2(math.sqrt(r))) - 8)
    out = subprocess.run(["./rho1", str(E.p), str(E.a), str(E.b), str(r), str(P[0]), str(P[1]), str(Q[0]), str(Q[1]), str(dpb), str(1000 * bits + idx), str(W)],
                         capture_output=True, text=True, timeout=3600).stdout
    d = json.loads(out)
    k = int(d["k"])
    ok = E.mul(k, P) == Q
    return {"bits": bits, "idx": idx, "p": E.p, "a": E.a, "b": E.b, "r": r, "P": P, "Q": Q, "k": k, "steps": d["steps"],
            "dps": d["dps"], "trails": d["trails"], "dp_bits": dpb, "walkers": W, "ok_python": bool(ok)}

if __name__ == "__main__":
    t0 = time.time()
    jobs = [(b, i) for b in SIZES for i in range(NINST)]
    with Pool(10) as pool:
        res = pool.map(one, jobs, chunksize=1)
    json.dump(res, open("results.json", "w"))
    print("runs", len(res), "all verified", all(x["ok_python"] for x in res), "secs", round(time.time() - t0, 1))

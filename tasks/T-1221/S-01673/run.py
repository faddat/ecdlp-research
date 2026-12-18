#!/usr/bin/env python3
"""Local driver T-1221: random prime-order j=0 curves, plain vs class DP rho in C (./rho3), results.json."""
import math, random, json, subprocess, time
from multiprocessing import Pool
import cyc_base as cb

SIZES = (40, 44, 48)
NINST = 100
W = 16

def one(args):
    bits, idx = args
    rng = random.Random(f"T1221-{bits}-{idx}")
    E, P, r, extra = cb.make_curve(bits, "G6", rng)
    beta, lam = extra
    n = rng.randrange(1, r)
    Q = E.mul(n, P)
    rec = {"bits": bits, "idx": idx, "p": E.p, "b": E.b, "r": r, "P": P, "Q": Q, "beta": beta, "lam": lam, "runs": {}}
    for name, cls in (("plain", 0), ("class", 1)):
        d_cls = max(4, round(math.log2(math.sqrt(r / (6 if cls else 1)))) - 8)
        out = subprocess.run(["./rho3", str(E.p), str(E.b), str(r), str(P[0]), str(P[1]), str(Q[0]), str(Q[1]), str(beta), str(lam),
                              str(cls), str(d_cls), str(1000 * bits + idx), str(W)], capture_output=True, text=True, timeout=7200).stdout
        d = json.loads(out); d["dp_bits"] = d_cls
        d["ok_python"] = bool(E.mul(int(d["k"]), P) == Q)
        rec["runs"][name] = d
    return rec

if __name__ == "__main__":
    t0 = time.time()
    with Pool(10) as pool:
        res = pool.map(one, [(b, i) for b in SIZES for i in range(NINST)], chunksize=1)
    for r in res:
        for v in r["runs"].values(): v.pop("verified", None)
    json.dump(res, open("results.json", "w"), separators=(",", ":"))
    print("instances", len(res), "all verified", all(v["ok_python"] for r in res for v in r["runs"].values()), "secs", round(time.time() - t0, 1))

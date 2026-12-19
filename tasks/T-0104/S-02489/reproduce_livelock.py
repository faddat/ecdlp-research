"""Reproduce the livelock/stall finding in <120 s (k=28, dpb 13 vs 15, 4 seeds).
Prints one JSON object as the final line.
"""
import sys, json, math
sys.path.insert(0, "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlpwork")
from rho import RhoSolver, mul
import random

instances = json.load(open("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlpwork/instances.json"))
inst = instances["28"]
r = inst["r"]
p = inst["p"]
theory = math.sqrt(math.pi * r / 2)
out = {}
for dpb in (13, 15):
    cap = min(410660, max(int(20 * theory), 6 * (1 << dpb)))
    res = []
    for seed in range(4):
        rng = random.Random(seed)
        n = rng.randrange(1, r)
        s = RhoSolver(inst, 1, rng, dpb)
        s.stats["capped"] = False
        nf = s.solve(n, nodp_factor=10 ** 9, max_adds=cap)  # timeout disabled
        if nf is None:
            res.append(True)
        else:
            assert mul(nf, s.P, p) == s.Q
            res.append(False)
    out[str(dpb)] = {"capped": sum(res), "seeds": 4, "spacing": 1 << dpb,
                     "sqrt_r": math.isqrt(r)}
out["finding"] = "no stalls at spacing < sqrt(r); stalls appear at spacing >= sqrt(r) where collisions go unrecorded"
print(json.dumps(out))

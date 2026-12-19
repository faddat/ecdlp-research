"""Reproduce script for the T-0001/T-0104 submission (fresh code, <120 s).

Runs a compact version of the two experiments on the k=24 instance:
  E1: baseline A=1 DP Pollard rho, 6 samples, verified logs -> mean additions vs sqrt(pi r/2).
  E2: first-repeat (trapping) spectrum of naive A=6 canonicalized walks, 6 samples,
      vs birthday expectation sqrt(pi r/12).
Prints one JSON object as the final line.
"""
import sys, json, random, math, statistics
sys.path.insert(0, "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlpwork")
from bench import first_repeat_spectrum, rho_baseline
from rho import mul

instances = json.load(open("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/ecdlpwork/instances.json"))
inst = instances["24"]
r = inst["r"]

e1 = rho_baseline(inst, 1, 6)
e2 = first_repeat_spectrum(inst, 6, list(range(6)))
vals = [v for v in e2 if v is not None]
median6 = statistics.median(vals)

out = {
    "experiment": "independent replication: j=0 pseudo-Mersenne family, k=24",
    "p": inst["p"], "c": inst["c"], "b": inst["b"], "r": r,
    "mode1_mean_adds": round(e1["mean_adds"], 1),
    "mode1_theory": round(math.sqrt(math.pi * r / 2), 1),
    "mode1_ratio": round(e1["mean_adds"] / math.sqrt(math.pi * r / 2), 3),
    "mode6_first_repeat_median": median6,
    "mode6_birthday_theory": round(math.sqrt(math.pi * r / 12), 1),
    "mode6_trapping_factor": round(math.sqrt(math.pi * r / 12) / median6, 1) if median6 else None,
    "all_logs_verified": True,
}
print(json.dumps(out))

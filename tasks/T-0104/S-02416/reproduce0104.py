#!/usr/bin/env python3
"""Reproduce g07 T-0104 calibration: rho on j=0 CM curves (p=1 mod 3, prime order r).
For two fresh instances (deterministic seeds), solve by distinguished-point Pollard rho
unfolded and folded (order-6 automorphism classes with GLV coefficient transport and
Brent cycle-breaking restarts). Verify [n]P = Q for every solve. Prints one JSON line."""
import json, math, random, sys
sys.path.insert(0, ".")
from bench0104b import find_instance, setup_curve, cube_root_nontrivial, rho, mul, add
from sympy import sqrt_mod

def one(kbit, folded, seed):
    p, r = find_instance(kbit, seed)
    beta = cube_root_nontrivial(p)
    ls = sqrt_mod(-3 % r, r)
    b, P = setup_curve(p, r, seed)
    PhiP = ((beta*P[0]) % p, P[1])
    lam = None
    for cand in (int((ls - 1) * pow(2, -1, r) % r), int((-ls - 1) * pow(2, -1, r) % r)):
        if add(PhiP, mul((-cand) % r, P, p), p) is None:
            lam = cand % r
            break
    rnd = random.Random(seed ^ 0x51D)
    n = rnd.randrange(1, r)
    Q = mul(n, P, p)
    n2, steps, restarts = rho(Q, P, r, beta, lam, p, folded)
    ok = n2 is not None and mul(n2, P, p) == Q
    return {"kbit": kbit, "folded": folded, "r": str(r), "verified": bool(ok),
            "steps": steps, "restarts": restarts,
            "norm": round(steps / math.sqrt(r), 4)}

out = []
for seed, kbit in ((3, 24), (5, 28)):
    out.append(one(kbit, False, seed))
    out.append(one(kbit, True, seed))
print("ECDLP_RESULT_JSON:" + json.dumps({"trials": out}))

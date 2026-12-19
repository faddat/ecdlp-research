#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for the Lean file MuKFoldFloyd.lean.

Recomputes every published numeric value: exact orders of zeta = 6, 2, 3
mod 7; the degenerate m-lap meetings (zero drift) for k = 2, 3, 6; the
(m+1)-lap folded states; and the recovery equations.  Mirrors the
`decide` examples in the Lean file.
"""
import json

R = 7
def step(zeta, da, db):
    def f(x):
        return ((zeta * x[0] + da) % R, (zeta * x[1] + db) % R)
    return f

def iterate(f, m, x):
    for _ in range(m):
        x = f(x)
    return x

def exact_order(zeta, bound=12):
    p = 1
    v = zeta % R
    while v != 1 and p <= bound:
        v = (v * zeta) % R
        p += 1
    return p

out = {}
# exact orders
out["order_zeta6"] = exact_order(6)
out["order_zeta2"] = exact_order(2)
out["order_zeta3"] = exact_order(3)

# k=2: zeta=6, O=(1,4), x=(2,3), d=2
f2 = step(6, 1, 4)
out["k2_T2"] = list(iterate(f2, 2, (2, 3)))
out["k2_T3"] = list(iterate(f2, 3, (2, 3)))
out["k2_sigma_O"] = list(((6 * 2 + 1) % R, (6 * 3 + 4) % R))
den = (6 - 1) * 3 + 4
num = (6 - 1) * 2 + 1
out["k2_den"] = den % R
out["k2_num"] = num % R
out["k2_recovery_n"] = next(n for n in range(R) if (n * den - num) % R == 0)

# k=3: zeta=2, O=(5,3), x=(1,2), d=3
f3 = step(2, 5, 3)
out["k3_T3"] = list(iterate(f3, 3, (1, 2)))
out["k3_T4"] = list(iterate(f3, 4, (1, 2)))
out["k3_sigma_O"] = list(((2 * 1 + 5) % R, (2 * 2 + 3) % R))
den = (2 - 1) * 2 + 3
num = (2 - 1) * 1 + 5
out["k3_den"] = den % R
out["k3_num"] = num % R
out["k3_recovery_n"] = next(n for n in range(R) if (n * den - num) % R == 0)

# k=6: zeta=3, O=(2,5), x=(1,1), d=6
f6 = step(3, 2, 5)
out["k6_T6"] = list(iterate(f6, 6, (1, 1)))
out["k6_T7"] = list(iterate(f6, 7, (1, 1)))
out["k6_sigma_O"] = list(((3 * 1 + 2) % R, (3 * 1 + 5) % R))
den = (3 - 1) * 2 + 5
num = (3 - 1) * 1 + 2
out["k6_den"] = den % R
out["k6_num"] = num % R
out["k6_recovery_n"] = next(n for n in range(R) if (n * den - num) % R == 0)

# headline assertions
assert out["order_zeta6"] == 2 and out["order_zeta2"] == 3 and out["order_zeta3"] == 6
assert out["k2_T2"] == [2, 3] and out["k2_T3"] == [6, 1] == out["k2_sigma_O"]
assert out["k3_T3"] == [1, 2] and out["k3_T4"] == [0, 0] == out["k3_sigma_O"]
assert out["k6_T6"] == [1, 1] and out["k6_T7"] == [5, 1] == out["k6_sigma_O"]
assert out["k2_den"] != 0 and out["k3_den"] != 0 and out["k6_den"] != 0
print("ECDLP_RESULT_JSON:" + json.dumps(out))

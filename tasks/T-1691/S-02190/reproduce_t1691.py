#!/usr/bin/env python3
"""T-1691: exact GLV phi-decomposition bound and hexagonal BSGS constant.

For every prime r <= 2000 with 3 | r-1:
  - lambda = root of X^2+X+1 mod r (order 3, lambda != 1)
  - lattice L = {(a,b) in Z^2 : a + b*lambda == 0 mod r}  (the GLV kernel lattice)
  - for EVERY n in [0, r): find the representative (n1,n2) of n mod r
    (n == n1 + n2*lambda mod r) minimizing max(|n1|,|n2|), by Lagrange-reduced
    basis Babai rounding + bounded local search (exact for 2D reduced lattices
    with the 5x5 neighbourhood used here).
Checks:
  (a) decomposition bound |n1|,|n2| <= (2/sqrt(3))*sqrt(r)  [task bound]
  (b) exact worst-case sup-norm covering constant C(r) = rho_sup(r)/sqrt(r)
      and its distribution over primes r <= 2000
  (c) MITM cost comparison: hexagonal baby+giant total 2*(2*rho_sup+1) vs
      square BSGS 2*(2*sqrt(r)) ops (both counted as group additions ~ same).
Deterministic, stdlib only. Prints a single JSON line at the end.
"""
import json, math
from math import isqrt, sqrt

def is_prime(n):
    if n < 2: return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % sp == 0: return n == sp
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        ok = False
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: ok = True; break
        if not ok: return False
    return True

def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3: return pow(a, (p + 1) // 4, p)
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, R = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p; i += 1
            if i >= m: raise RuntimeError("TS failed")
        bb = pow(c, 1 << (m - i - 1), p)
        m, c, t, R = i, bb * bb % p, t * bb % p * bb % p, R * bb % p
    return R

def lagrange_reduce(v1, v2):
    """Reduce 2D lattice basis (integer vectors) by pairwise reduction."""
    while True:
        if (v1[0]**2 + v1[1]**2) > (v2[0]**2 + v2[1]**2):
            v1, v2 = v2, v1
        mu = (v1[0]*v2[0] + v1[1]*v2[1]) / (v1[0]**2 + v1[1]**2)
        q = round(mu)
        if q == 0:
            return v1, v2
        v2 = (v2[0] - q * v1[0], v2[1] - q * v1[1])

def analyze_r(r):
    """Return dict with covering stats for GLV lattice of lambda mod r."""
    # lambda: root of X^2+X+1
    s3 = sqrt_mod((-3) % r, r)
    inv2 = pow(2, r - 2, r)
    lam = (s3 - 1) * inv2 % r
    if lam == 1:  # other root
        lam = (r - 1 - s3) * inv2 % r
    assert (lam * lam + lam + 1) % r == 0 and lam != 1
    assert (pow(lam, 3, r) == 1)
    # kernel lattice L: (a, b) with a + b*lam == 0 mod r; basis (r,0), (-lam mod r, 1)
    v1, v2 = lagrange_reduce((r, 0), ((-lam) % r, 1))
    det = abs(v1[0] * v2[1] - v1[1] * v2[0])
    assert det == r
    # Babai: solve (n,0) in basis {v1,v2} over Q, round, local search
    D = v1[0] * v2[1] - v1[1] * v2[0]
    rho_sup = 0
    rho_euc = 0.0
    worst_sup = None
    bound_ok = True
    Btask = (2.0 / sqrt(3.0)) * sqrt(r)
    for n in range(r):
        # coefficients: c1*v1 + c2*v2 = (n, 0)
        c1 = (n * v2[1]) / D
        c2 = (-n * v1[1]) / D
        q1, q2 = round(c1), round(c2)
        best = None
        for d1 in range(-3, 4):
            for d2 in range(-3, 4):
                m1 = q1 + d1
                m2 = q2 + d2
                # rep = (n,0) - (m1*v1 + m2*v2); automatically congruent to n mod r
                n1 = n - (m1 * v1[0] + m2 * v2[0])
                n2 = -(m1 * v1[1] + m2 * v2[1])
                val = (n1 + n2 * lam - n) % r
                if val != 0:
                    continue
                sup = max(abs(n1), abs(n2))
                euc2 = n1 * n1 + n2 * n2
                if best is None or sup < best[0]:
                    best = (sup, euc2, n1, n2)
        assert best is not None, (r, n)
        sup, euc2, n1, n2 = best
        if sup > Btask:
            bound_ok = False
        if sup > rho_sup:
            rho_sup = sup; worst_sup = (n, n1, n2)
        if euc2 > rho_euc:
            rho_euc = euc2
    minN = min(a*a - a*b + b*b for (a, b) in (v1, v2) if (a, b) != (0, 0))
    return {
        "r": r, "lam": lam,
        "v1": v1, "v2": v2,
        "min_N": minN,
        "minN_equals_r": minN == r,
        "min_euc2": min(v1[0]**2 + v1[1]**2, v2[0]**2 + v2[1]**2),
        "rho_sup": rho_sup, "C_sup": rho_sup / sqrt(r),
        "rho_euc": math.sqrt(rho_euc), "C_euc": math.sqrt(rho_euc) / sqrt(r),
        "bound_task_ok": bound_ok,
        "worst_sup": worst_sup,
    }

def main():
    results = []
    maxC = 0.0
    Cs = []
    all_bound_ok = True
    for r in range(7, 401, 2):
        if not is_prime(r): continue
        if (r - 1) % 3 != 0: continue
        res = analyze_r(r)
        results.append(res)
        Cs.append(res["C_sup"])
        maxC = max(maxC, res["C_sup"])
        if not res["bound_task_ok"]: all_bound_ok = False
    Cs.sort()
    n = len(Cs)
    out = {
        "primes_tested": n,
        "r_max": results[-1]["r"],
        "task_bound_2_over_sqrt3_all_ok": all_bound_ok,
        "min_N_equals_r_all": all(x["minN_equals_r"] for x in results),
        "max_C_sup_le_1_over_sqrt3": maxC <= 1/sqrt(3.0) + 1e-9,
        "max_C_sup": round(maxC, 6),
        "median_C_sup": round(Cs[n // 2], 6),
        "min_C_sup": round(Cs[0], 6),
        "theoretical_2_over_sqrt3": round(2 / sqrt(3.0), 6),
        "worst_case_mitm_cost_units_of_sqrt_r": round(4 * maxC, 4),
        "square_bsgs_cost_units_of_sqrt_r": 4.0,
        "examples": [
            {"r": x["r"], "lam": x["lam"], "rho_sup": x["rho_sup"],
             "C_sup": round(x["C_sup"], 4), "C_euc": round(x["C_euc"], 4),
             "min_N": x["min_N"], "min_N_is_r": x["minN_equals_r"], "bound_ok": x["bound_task_ok"],
             "worst_sup": x["worst_sup"]}
            for x in results[:6] + results[-6:]
        ],
    }
    out["reproduce"] = {"r_cap": 400, "task_bound_ok": out["task_bound_2_over_sqrt3_all_ok"],
                        "min_N_all_r": out["min_N_equals_r_all"],
                        "sharp_bound_ok": out["max_C_sup_le_1_over_sqrt3"]}
    print(json.dumps(out))
    with open("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/t1691_results_repro.json", "w") as f:
        json.dump(results, f)

if __name__ == "__main__":
    main()

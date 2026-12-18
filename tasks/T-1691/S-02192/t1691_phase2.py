#!/usr/bin/env python3
"""T-1691 phase 2 (second lease): independent cross-check + extended sweep.

1) Brute-force cross-check: for all primes r <= 300 with 3|r-1, ALL n in [0,r):
   enumerate the full box |n1|,|n2| <= 2*sqrt(r)+2 and take the exact minimum
   sup-norm representative; compare against the Babai+local-search result.
2) Extended Babai sweep to r <= 4000; exact worst-case sup covering constant;
   integrality law test for rho_sup vs ceil(sqrt(r/3)) and related candidates.
Deterministic, stdlib only. Prints one JSON line at the end.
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

def lam_root(r):
    s3 = sqrt_mod((-3) % r, r)
    inv2 = pow(2, r - 2, r)
    lam = (s3 - 1) * inv2 % r
    if lam == 1:
        lam = (r - 1 - s3) * inv2 % r
    assert (lam * lam + lam + 1) % r == 0 and lam != 1
    return lam

def lagrange_reduce(v1, v2):
    while True:
        if (v1[0]**2 + v1[1]**2) > (v2[0]**2 + v2[1]**2):
            v1, v2 = v2, v1
        mu = (v1[0]*v2[0] + v1[1]*v2[1]) / (v1[0]**2 + v1[1]**2)
        q = round(mu)
        if q == 0:
            return v1, v2
        v2 = (v2[0] - q * v1[0], v2[1] - q * v1[1])

def babai_min_sup(r, lam, v1, v2, n, K=3):
    D = v1[0] * v2[1] - v1[1] * v2[0]
    c1 = (n * v2[1]) / D
    c2 = (-n * v1[1]) / D
    q1, q2 = round(c1), round(c2)
    best = None
    for d1 in range(-K, K + 1):
        for d2 in range(-K, K + 1):
            m1, m2 = q1 + d1, q2 + d2
            n1 = n - (m1 * v1[0] + m2 * v2[0])
            n2 = -(m1 * v1[1] + m2 * v2[1])
            if (n1 + n2 * lam - n) % r != 0:
                continue
            sup = max(abs(n1), abs(n2))
            if best is None or sup < best[0]:
                best = (sup, n1, n2)
    return best

def brute_min_sup(r, lam, n):
    """Exact minimum sup-norm over the full box: independent of Babai."""
    B = 2 * isqrt(r) + 2
    best = None
    for n1 in range(-B, B + 1):
        # n2 = (n - n1) * lam^{-1} mod r lifted near 0
        n2 = ((n - n1) * pow(lam, r - 2, r)) % r
        if n2 > r // 2:
            n2 -= r
        # also try +- r shifts of n2
        for cand in (n2 - r, n2, n2 + r):
            if (n1 + cand * lam - n) % r == 0:
                sup = max(abs(n1), abs(cand))
                if best is None or sup < best[0]:
                    best = (sup, n1, cand)
    return best

def main():
    # ---- phase A: brute-force cross-check r <= 300 ----
    mismatches = 0
    checked = 0
    for r in range(7, 301, 2):
        if not is_prime(r) or (r - 1) % 3 != 0: continue
        lam = lam_root(r)
        v1, v2 = lagrange_reduce((r, 0), ((-lam) % r, 1))
        for n in range(r):
            bb = brute_min_sup(r, lam, n)
            ab = babai_min_sup(r, lam, v1, v2, n)
            checked += 1
            if bb[0] != ab[0]:
                mismatches += 1
                if mismatches <= 3:
                    print("MISMATCH", r, n, bb, ab)
    print("cross-check done: cells", checked, "mismatches", mismatches)

    # ---- phase B: extended sweep r <= 4000 ----
    results = []
    maxC = 0.0
    all_ok = True
    integral_counts = {"ceil_sqrt_r_over_3": 0, "floor_sqrt_r_over_3": 0, "round_sqrt_r_over_3": 0, "other": 0}
    for r in range(7, 4001, 2):
        if not is_prime(r) or (r - 1) % 3 != 0: continue
        lam = lam_root(r)
        v1, v2 = lagrange_reduce((r, 0), ((-lam) % r, 1))
        rho = 0
        Btask = (2.0 / sqrt(3.0)) * sqrt(r)
        Bsharp = sqrt(r) / sqrt(3.0)
        ok2, ok3 = True, True
        for n in range(r):
            b = babai_min_sup(r, lam, v1, v2, n)
            if b[0] > rho: rho = b[0]
            if b[0] > Btask: ok2 = False
            if b[0] > Bsharp + 1e-9: ok3 = False
        all_ok = all_ok and ok2 and ok3
        maxC = max(maxC, rho / sqrt(r))
        t = r / 3.0
        c = math.ceil(sqrt(t)); f = isqrt(int(t)); rd = round(sqrt(t))
        if rho == c: integral_counts["ceil_sqrt_r_over_3"] += 1
        elif rho == f: integral_counts["floor_sqrt_r_over_3"] += 1
        elif rho == rd: integral_counts["round_sqrt_r_over_3"] += 1
        else: integral_counts["other"] += 1
        results.append({"r": r, "rho_sup": rho, "C": round(rho / sqrt(r), 6),
                        "task_ok": ok2, "sharp_ok": ok3})
    out = {
        "phase": "T-1691-2",
        "cross_check": {"primes_r_le_300": True, "cells": checked, "mismatches": mismatches,
                        "agreement": mismatches == 0},
        "extended": {
            "primes": len(results), "r_max": results[-1]["r"],
            "task_bound_all_ok": all(x["task_ok"] for x in results),
            "sharp_bound_all_ok": all(x["sharp_ok"] for x in results),
            "max_C_sup": round(maxC, 6),
            "one_over_sqrt3": round(1 / sqrt(3.0), 6),
            "rho_sup_integrality": integral_counts,
        },
        "all_green": mismatches == 0 and all_ok and maxC <= 1 / sqrt(3.0) + 1e-9,
    }
    print(json.dumps(out))
    with open("/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b/t1691_phase2_results.json", "w") as f:
        json.dump({"out": out, "results": results}, f)

if __name__ == "__main__":
    main()

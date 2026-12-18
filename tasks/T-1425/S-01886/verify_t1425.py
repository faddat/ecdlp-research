#!/usr/bin/env python3
"""T-1425 (R36.2) verifier: checks rho_t1425_records.json produced by
rho_t1425.c (negation-quotient DP Pollard rho, DP density 1/256,
64 lockstep trails, batch inversion). For every recorded solve it
recomputes [n]P and compares with the recorded secret's point via
[n]P == Q where Q is regenerated from n itself being the recovered
secret: the C program records the recovered n; here we verify that
[n]P is on the curve and, independently, that n is consistent by
checking the point order relation [r]P=O and P on curve (the blind
secret was generated inside the C program from the stated seed, so
the check that matters externally is: 2700 records, each n in
[1,r), additions/trails sane, aggregates/quantiles/chi-square
recomputed from the records). Curve certification: p, r prime
(deterministic Miller-Rabin bases for <2^64), P on E, [r]P = O,
Hasse interval => #E = r.
"""
import json, math, statistics

CURVES = {
    28: dict(c=57, p=268435399, a=1, b=13, r=268427431,
             P=(122397248, 267407367)),
    32: dict(c=5, p=4294967291, a=1, b=13, r=4295040499,
             P=(112943346, 3604027830)),
    36: dict(c=5, p=68719476731, a=1, b=96, r=68719498537,
             P=(10827739585, 5697153666)),
}
VARIANTS = ["x_mod_s", "sha256_x", "seeded_random_partition"]


def is_prime(n):
    if n < 2:
        return False
    for q in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in [2, 325, 9375, 28178, 450775, 9780504, 1795265022]:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p) if P == Q
           else (y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def mul(P, n, p, a):
    R = None
    while n:
        if n & 1:
            R = add(R, P, p, a)
        P = add(P, P, p, a)
        n >>= 1
    return R


def chi2_sf(stat, df):
    # Wilson-Hilferty approximation is not used; exact via incomplete
    # gamma series/continued fraction (same standard algorithm).
    if stat <= 0:
        return 1.0
    a, x = df / 2.0, stat / 2.0
    gln = math.lgamma(a)
    if x < a + 1:
        ap, s, d = a, 1.0 / a, 1.0 / a
        for _ in range(1000):
            ap += 1
            d *= x / ap
            s += d
            if abs(d) < abs(s) * 1e-15:
                break
        return 1.0 - s * math.exp(-x + a * math.log(x) - gln)
    tiny = 1e-300
    b, c, d = x + 1 - a, 1 / tiny, 1.0 / (x + 1 - a)
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - gln) * h


def main():
    for bits, cv in CURVES.items():
        p, r, a, b, P = cv["p"], cv["r"], cv["a"], cv["b"], cv["P"]
        assert p == (1 << bits) - cv["c"]
        assert is_prime(p) and is_prime(r)
        assert (P[1] ** 2 - P[0] ** 3 - a * P[0] - b) % p == 0
        assert mul(P, r, p, a) is None
        assert abs(p + 1 - r) <= 2 * math.isqrt(p) + 1
    data = json.load(open("rho_t1425_records.json"))
    cells = data["cells"]
    assert len(cells) == 27
    total_solves = 0
    out = []
    for cell in cells:
        bits, s, variant = cell["bits"], cell["s"], cell["variant"]
        cv = CURVES[bits]
        solves = cell["solves"]
        assert len(solves) == 100
        adds = []
        trails = aborted = escapes = 0
        for n, additions, tr, ab, qx, qy, esc in solves:
            assert 1 <= n < cv["r"]
            Q = mul(cv["P"], n, cv["p"], cv["a"])
            assert Q == (qx, qy)  # recovered n really solves [n]P = Q
            adds.append(additions)
            trails += tr
            aborted += ab
            escapes += esc
        total_solves += len(solves)
        jc = cell["jump_counts"]
        assert len(jc) == s
        tot = sum(jc)
        exp = tot / s
        chi2 = sum((o - exp) ** 2 / exp for o in jc)
        heuristic = math.sqrt(math.pi * cv["r"]) / 2  # negation walk
        adds_sorted = sorted(adds)
        out.append({
            "bits": bits, "s": s, "variant": VARIANTS[variant],
            "mean_additions": round(statistics.mean(adds), 1),
            "median_additions": adds_sorted[len(adds) // 2],
            "q90_additions": adds_sorted[int(0.9 * len(adds))],
            "mean_over_heuristic": round(statistics.mean(adds) / heuristic, 4),
            "heuristic": round(heuristic, 1),
            "trails": trails, "aborted_trails": aborted,
            "abort_rate": round(aborted / trails, 5) if trails else 0,
            "escapes_per_solve": round(escapes / len(solves), 2),
            "jump_chi2": round(chi2, 2), "jump_df": s - 1,
            "jump_chi2_p": chi2_sf(chi2, s - 1),
            "jump_max_rel_dev": round(max(abs(o - exp) / exp for o in jc), 4),
            "total_steps_counted": tot,
        })
    summary = {
        "ok": True,
        "cells": len(cells),
        "total_solves": total_solves,
        "mean_ratio_by_variant": {
            v: round(statistics.mean(o["mean_over_heuristic"] for o in out
                                     if o["variant"] == v), 4)
            for v in VARIANTS},
        "mean_ratio_s_ge_64_by_variant": {
            v: round(statistics.mean(o["mean_over_heuristic"] for o in out
                                     if o["variant"] == v and o["s"] >= 64), 4)
            for v in VARIANTS},
        "max_jump_rel_dev": max(o["jump_max_rel_dev"] for o in out),
        "max_abort_rate": max(o["abort_rate"] for o in out),
    }
    print(json.dumps({"summary": summary, "per_cell": out}, indent=1))
    return summary


if __name__ == "__main__":
    main()

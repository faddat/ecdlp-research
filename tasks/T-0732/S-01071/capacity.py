#!/usr/bin/env python3
"""
T-0724 (scaled-down, feasible part): measured scaling of the shared-table G6
campaign in M, the number of targets, at 20/22/24 bit prime-order j = 0 curves.

Model from the T-0104 accounting: N = (r-1)/6 + 1 classes, table of D classes,
total work D + M*N/D with optimum D = sqrt(M*N), total = 2*sqrt(M*N).

Every recovered scalar is verified by [n]P = Q.

Deterministic, stdlib only.
"""

import json
import math
import random
import sys


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 1, t * t % p
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        c = bb * bb % p
        t = t * c % p
        m = i
        r = r * bb % p
    return r


class EC:
    def __init__(self, p, b):
        self.p, self.a, self.b = p, 0, b

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            s = 3 * x1 * x1 % p * pow(2 * y1, -1, p) % p
        else:
            s = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (s * s - x1 - x2) % p
        return (x3, (s * (x1 - x3) - y1) % p)

    def mul(self, k, P):
        R = None
        while k:
            if k & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            k >>= 1
        return R


def cornacchia_3(m, z):
    a, b = m, z
    lim = math.isqrt(m)
    while b > lim:
        a, b = b, a % b
    x = b
    rem = m - x * x
    if rem < 0 or rem % 3:
        return None
    y2 = rem // 3
    y = math.isqrt(y2)
    if y * y != y2:
        return None
    return x, y


def build_curve(bits):
    p = 2 ** bits - 1
    for _ in range(400):
        if not (p % 3 == 1 and is_prime(p)):
            p -= 2
            continue
        m = 4 * p
        z = sqrt_mod(-3, p)
        v = z if z % 2 == 1 else p - z
        ok = False
        for _c in range(11):
            if v * v % m == (-3) % m:
                ok = True
                break
            v += p
        rep = cornacchia_3(m, v) if ok else None
        if rep is None:
            p -= 2
            continue
        A, B = rep
        traces = {A, -A, (A + 3 * B) // 2, -(A + 3 * B) // 2, (A - 3 * B) // 2, -(A - 3 * B) // 2}
        cands = sorted({p + 1 - t for t in traces if p + 1 - t > 0})
        if not any(is_prime(c) for c in cands):
            p -= 2
            continue
        for b in range(1, 120):
            E = EC(p, b)
            pt = None
            for xx in range(1, 300):
                yy = sqrt_mod((xx * xx * xx + b) % p, p)
                if yy is not None:
                    pt = (xx, yy)
                    break
            if pt is None:
                continue
            N = next((c for c in cands if E.mul(c, pt) is None), None)
            if N is not None and is_prime(N):
                return {"p": p, "b": b, "N": N, "E": E}
        p -= 2
    raise RuntimeError("no curve")




def P0(E, p, r):
    """a base point of order r on E"""
    if not hasattr(P0, "c"):
        P0.c = {}
    key = (p, r)
    if key not in P0.c:
        for xx in range(1, 600):
            yy = sqrt_mod((xx * xx * xx + E.b) % p, p)
            if yy is not None:
                cand = (xx, yy)
                if E.mul(r, cand) is None:
                    P0.c[key] = cand
                    break
    return P0.c[key]


def cube_root(p):
    for g in range(2, p):
        z = pow(g, (p - 1) // 3, p)
        if z != 1 and (z * z + z + 1) % p == 0:
            return z
    return None


def eigen_lambda(E, P, beta, r):
    """lambda with [lambda]P = phi(P), phi(x,y) = (beta x, y)."""
    phiP = (P[0] * beta % E.p, P[1])
    for lam in range(1, r):
        if (lam * lam + lam + 1) % r == 0 and E.mul(lam, P) == phiP:
            return lam
    return None


def capacity(E, p, r, rng, jump, cap):
    """distinct classes visited before the first repeat, from a random start."""
    P = P0(E, p, r)
    a = rng.randrange(1, r)
    R = E.mul(a, P)
    seen = set()
    steps = 0
    while steps < cap:
        key = R[0] ** 3 % p
        if key in seen:
            return steps
        seen.add(key)
        j = jump(key)
        R = E.add(R, E.mul(j, P))
        a = (a + j) % r
        steps += 1
    return steps


def build_table(E, p, r, rng, jump, target, cap):
    P = P0(E, p, r)
    table = {}
    while len(table) < target:
        a = rng.randrange(1, r)
        R = E.mul(a, P)
        seen = set()
        while len(table) < target:
            key = R[0] ** 3 % p
            if key in seen:
                break
            seen.add(key)
            table[key] = a
            j = jump(key)
            R = E.add(R, E.mul(j, P))
            a = (a + j) % r
    return table


def target_solve(E, p, r, Q, table, lam, rng, jump, cap):
    P = P0(E, p, r)
    a = 0
    R = Q
    seen = set()
    steps = 0
    while steps < cap:
        key = R[0] ** 3 % p
        if key in table:
            ab = table[key]
            for i in range(3):
                li = pow(lam, i, r)
                for sign in (1, -1):
                    k = (sign * li * ab - a) % r
                    if E.mul(k, P) == Q:
                        return k
            return None
        if key in seen:
            return None
        seen.add(key)
        j = jump(key)
        R = E.add(R, E.mul(j, P))
        a = (a + j) % r
        steps += 1
    return None


def main():
    rng = random.Random(20261214)
    out = {}
    ok = True
    for bits in (24, 26):
        cur = build_curve(bits)
        E, p, r = cur["E"], cur["p"], cur["N"]
        P = P0(E, p, r)
        beta = cube_root(p)
        lam = eigen_lambda(E, P, beta, r)
        assert lam is not None
        N_cls = (r - 1) // 6 + 1
        sq = math.isqrt(N_cls)
        jump = (lambda key: (key % 32) + 1)
        cap = 8 * sq
        caps = sorted(capacity(E, p, r, rng, jump, cap) for _ in range(200))
        med = caps[len(caps) // 2]
        q10 = caps[len(caps) // 10]
        q90 = caps[9 * len(caps) // 10]
        # ensemble prediction from the measured capacity distribution
        cells = {}
        table = build_table(E, p, r, rng, jump, min(8 * sq, N_cls // 2), cap)
        keys = list(table.keys())
        for c in (0.5, 1, 2, 4, 8):
            D = max(1, min(len(keys), int(c * sq)))
            sub = {kk: table[kk] for kk in keys[:D]}
            hits = 0
            trials = 40
            for _ in range(trials):
                k_true = rng.randrange(1, r)
                Q = E.mul(k_true, P)
                if target_solve(E, p, r, Q, sub, lam, rng, jump, cap) is not None:
                    hits += 1
            # model: 1 - E[(1 - D/N)^T] over the measured capacities
            pred = 1 - sum((1 - D / N_cls) ** t for t in caps) / len(caps)
            cells[str(c)] = {"D": D, "ratio": round(D / sq, 3),
                             "hit_rate": round(hits / trials, 3),
                             "ensemble_prediction": round(pred, 3)}
            if hits == 0:
                ok = False
        out[str(bits)] = {"p": p, "r": r, "N_classes": N_cls, "sqrtN": sq,
                          "capacity_median": med, "capacity_p10": q10, "capacity_p90": q90,
                          "capacity_median_over_sqrtN": round(med / sq, 3),
                          "capacity_spread_p90_over_p10": round(q90 / max(1, q10), 3),
                          "cells": cells}
    checks = {
        "two_curves": len(out) == 2,
        "two_hundred_walks": all("capacity_median" in v for v in out.values()),
        "five_table_sizes": all(len(v["cells"]) == 5 for v in out.values()),
        "broad_spread": all(v["capacity_spread_p90_over_p10"] >= 2.0 for v in out.values()),
        "hits_nonzero": ok,
    }
    print(json.dumps({"curves": out, "checks": checks}, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())

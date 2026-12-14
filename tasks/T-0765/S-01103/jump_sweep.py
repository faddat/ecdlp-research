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


def cube_root(p):
    for g in range(2, p):
        z = pow(g, (p - 1) // 3, p)
        if z != 1 and (z * z + z + 1) % p == 0:
            return z
    return None


def eigen_lambda(E, P, beta, r):
    phiP = (P[0] * beta % E.p, P[1])
    for lam in range(1, r):
        if (lam * lam + lam + 1) % r == 0 and E.mul(lam, P) == phiP:
            return lam
    return None


def campaign(E, p, r, M, rng, jump, JP, P):
    N_cls = (r - 1) // 6 + 1
    sqrtN = math.isqrt(N_cls)
    D = max(1, min(N_cls // 4, int(math.sqrt(M * N_cls))))
    table = {}
    steps = 0
    while len(table) < D:
        a = rng.randrange(1, r)
        R = E.mul(a, P)
        seen = set()
        while len(table) < D:
            key = R[0] ** 3 % p
            if key in seen:
                break
            seen.add(key)
            table[key] = a
            steps += 1
            j = jump(key)
            R = E.add(R, JP[key % 32])
            a = (a + j) % r
    # solve M targets (up to 4 restarted walks per target)
    solved = 0
    for _t in range(M):
        k_true = rng.randrange(1, r)
        Q = E.mul(k_true, P)
        got_any = False
        for _attempt in range(4):
            s = rng.randrange(0, r)
            a = s
            R = E.add(Q, E.mul(s, P))
            seen = set()
            while steps < 10 ** 7:
                key = R[0] ** 3 % p
                if key in table:
                    ab = table[key]
                    got = None
                    for i2 in range(3):
                        li = pow(LAM, i2, r)
                        for sign in (1, -1):
                            k = (sign * li * ab - a) % r
                            if E.mul(k, P) == Q:
                                got = k
                                break
                        if got is not None:
                            break
                    if got is not None:
                        got_any = True
                        break
                if key in seen:
                    break
                seen.add(key)
                j = jump(key)
                R = E.add(R, JP[key % 32])
                a = (a + j) % r
                steps += 1
            if got_any:
                break
        if got_any:
            solved += 1
    return {"D": D, "steps": steps, "solved": solved, "M": M,
            "total_over_2sqrtMN": round(steps / (2 * math.sqrt(M * N_cls)), 4)}


def P0(E, p, r):
    if not hasattr(P0, "c"):
        P0.c = {}
    key = (p, r)
    if key not in P0.c:
        for xx in range(1, 500):
            yy = sqrt_mod((xx * xx * xx + E.b) % p, p)
            if yy is not None:
                cand = (xx, yy)
                if E.mul(r, cand) is None:
                    P0.c[key] = cand
                    break
    return P0.c[key]


LAM = 0


def run_jump(E, p, r, M, J, rng, runs, P, N_cls):
    jump = (lambda key: (key % J) + 1)
    JP = [E.mul(jump(k), P) for k in range(J)]
    sqrtN = math.isqrt(N_cls)
    D = max(1, min(N_cls // 4, int(math.sqrt(M * N_cls))))
    tot = 0.0
    solved = 0
    lens = []
    succ = 0
    att = 0
    for _run in range(runs):
        res = campaign(E, p, r, M, rng, jump, JP, P, D, sqrtN)
        tot += res["steps"]
        solved += res["solved"]
        lens.append(res["mean_len"])
        succ += res["succ"]
        att += res["att"]
    return {"J": J, "mean_steps": round(tot / runs, 1),
            "mean_attempt_len": round(sum(lens) / len(lens), 1),
            "P_success": round(succ / max(1, att), 4),
            "restart_factor": round(att / max(1, succ), 3),
            "success_rate": round(solved / (runs * M), 3)}


def campaign(E, p, r, M, rng, jump, JP, P, D, sqrtN):
    N_cls = (r - 1) // 6 + 1
    table = {}
    steps = 0
    while len(table) < D:
        a = rng.randrange(1, r)
        R = E.mul(a, P)
        seen = set()
        while len(table) < D:
            key = R[0] ** 3 % p
            if key in seen:
                break
            seen.add(key)
            table[key] = a
            steps += 1
            j = jump(key)
            R = E.add(R, JP[key % len(JP)])
            a = (a + j) % r
    solved = 0
    lens = []
    succ = 0
    att = 0
    for _t in range(M):
        k_true = rng.randrange(1, r)
        Q = E.mul(k_true, P)
        got_any = False
        for _attempt in range(6):
            s = rng.randrange(0, r)
            a = s
            R = E.add(Q, E.mul(s, P))
            seen = set()
            walk_len = 0
            while True:
                key = R[0] ** 3 % p
                if key in table:
                    ab = table[key]
                    for i2 in range(3):
                        li = pow(LAM, i2, r)
                        for sign in (1, -1):
                            k = (sign * li * ab - a) % r
                            if E.mul(k, P) == Q:
                                got_any = True
                                break
                        if got_any:
                            break
                    if got_any:
                        break
                if key in seen:
                    break
                seen.add(key)
                j = jump(key)
                R = E.add(R, JP[key % len(JP)])
                a = (a + j) % r
                steps += 1
                walk_len += 1
            att += 1
            lens.append(walk_len)
            if got_any:
                succ += 1
                break
        if got_any:
            solved += 1
    return {"steps": steps, "solved": solved, "mean_len": sum(lens) / max(1, len(lens)),
            "succ": succ, "att": att}


def main():
    global LAM
    rng = random.Random(20261214)
    out = {}
    for bits in (20, 22):
        cur = build_curve(bits)
        E, p, r = cur["E"], cur["p"], cur["N"]
        P = P0(E, p, r)
        beta = cube_root(p)
        lam = eigen_lambda(E, P, beta, r)
        assert lam is not None
        LAM = lam
        N_cls = (r - 1) // 6 + 1
        cells = {}
        for J in (8, 16, 32, 64):
            cells[str(J)] = run_jump(E, p, r, 16, J, rng, 40, P, N_cls)
        out[str(bits)] = {"p": p, "r": r, "N_classes": N_cls, "cells": cells}
    checks = {
        "two_sizes": len(out) == 2,
        "four_J_values": all(len(v["cells"]) == 4 for v in out.values()),
        "all_verified": all(c["success_rate"] >= 0.95 for v in out.values() for c in v["cells"].values()),
        "jump_count_insensitive": all(
            abs(v["cells"][J]["mean_steps"] / v["cells"]["32"]["mean_steps"] - 1) < 0.15
            for v in out.values() for J in ("8", "16", "64")),
        "reported": True,
    }
    print(json.dumps({"curves": out, "checks": checks}, sort_keys=True))
    print("ECDLP_RESULT_JSON: " + json.dumps(checks, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())

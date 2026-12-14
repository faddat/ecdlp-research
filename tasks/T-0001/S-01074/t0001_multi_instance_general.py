#!/usr/bin/env python3
"""
T-0001 -- Multi-instance (amortized) accounting for GENERAL prime-field ECDLP.

For a random curve E/F_p with prime group order r (no CM structure; Aut(E) = {+-1})
the per-instance cost of a distinguished r-adding walk is Theta(sqrt(r)), and the
only free quotient is the negation map, so collisions are detected on x and the
effective space is N = (r-1)/2 + 1.

This script measures the shared-table multi-target trade-off

    total work = (table build) + M * (online per target) = D + M * N / D ,
    minimised at D = sqrt(M*N) with value 2*sqrt(M*N) = sqrt(2) * sqrt(M r) ,

on three prime-order curves (26, 32 and 36 bits) with M in {1, 4, 16}, a fresh
table of D = min(sqrt(M*N), Dcap) x-classes per cell, and every recovered scalar
verified by recomputing [n]P and comparing with Q.

Pure Python 3, standard library only, deterministic given SEED.
Output: last stdout line "ECDLP_RESULT_JSON: {...}".
"""

import json
import math
import random
import sys
import time
from math import isqrt

SEED = 20261219
PREFIX = "ECDLP_RESULT_JSON: "
DCAP = 300000


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def tonelli(n, p):
    n %= p
    if n == 0:
        return 0
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, res = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m, c = i, bb * bb % p
        t, res = t * c % p, res * bb % p
    return res


class Curve:
    __slots__ = ("a", "b", "p")

    def __init__(self, a, b, p):
        self.a, self.b, self.p = a % p, b % p, p

    def neg(self, P):
        return None if P is None else (P[0], (-P[1]) % self.p)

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
            lam = (3 * x1 * x1 + self.a) % p * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        return (x3, (lam * (x1 - x3) - y1) % p)

    def mul(self, n, P):
        if P is None or n == 0:
            return None
        if n < 0:
            n = -n
            P = self.neg(P)
        R = None
        Q = P
        while n:
            if n & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            n >>= 1
        return R

    def on_curve(self, P):
        if P is None:
            return True
        x, y = P
        return (y * y - (x * x * x + self.a * x + self.b)) % self.p == 0


def rand_point(E, rng):
    p = E.p
    while True:
        x = rng.randrange(p)
        v = (x * x * x + E.a * x + E.b) % p
        if v == 0:
            continue
        if pow(v, (p - 1) // 2, p) != 1:
            continue
        y = tonelli(v, p)
        P = (x, y)
        if E.on_curve(P):
            return P


def point_order(p, P, E):
    s = isqrt(4 * p) + 4
    lo = max(3, p + 1 - s)
    hi = p + 1 + s
    m = isqrt(hi - lo + 1) + 1
    negP = E.neg(P)
    baby = {}
    Q = E.neg(E.mul(lo, P))
    for j in range(m):
        if Q is not None:
            baby.setdefault(Q[0], []).append(j)
        Q = E.add(Q, negP)
    step = E.mul(m, P)
    cur = None
    for i in range(m + 1):
        if cur is not None:
            for j in baby.get(cur[0], ()):
                k = lo + i * m + j
                if 3 < k <= hi and E.mul(k, P) is None:
                    return k
        cur = step if cur is None else E.add(cur, step)
    return None


class Instance:
    pass


def make_instance(bits, rng, max_curves=4000):
    curves = 0
    while curves < max_curves:
        p = rng.randrange(1 << (bits - 1), 1 << bits) | 1
        if not is_prime(p):
            continue
        curves += 1
        E = Curve(rng.randrange(0, p), rng.randrange(1, p), p)
        P = rand_point(E, rng)
        if P is None:
            continue
        r = point_order(p, P, E)
        if r is not None and r > 3 and is_prime(r):
            inst = Instance()
            inst.p, inst.E, inst.P, inst.r = p, E, P, r
            return inst
    return None


def build_table(E, P, r, D, rng, jump, JP, N):
    """Store D distinct x-classes with the scalar of a representative point."""
    p = E.p
    table = {}
    ops = 0
    guard_max = 8 * isqrt(N) + 200
    L = len(jump)
    while len(table) < D:
        a = rng.randrange(r)
        R = E.mul(a, P)
        guard = 0
        while R is not None and guard < guard_max and len(table) < D:
            x = R[0]
            if x in table:
                break
            table[x] = a
            idx = x % L
            R = E.add(R, JP[idx])
            a = (a + jump[idx]) % r
            ops += 1
            guard += 1
    return table, ops


def solve_with_table(E, P, Q, r, table, rng, jump, JP, N):
    p = E.p
    L = len(jump)
    cap = 6 * isqrt(N) + 200
    ops = 0
    for _attempt in range(8):
        s = rng.randrange(r)
        R = E.add(Q, E.mul(s, P))
        steps = 0
        while R is not None and steps < cap:
            x = R[0]
            a_st = table.get(x)
            if a_st is not None:
                for n in ((a_st - s) % r, (-a_st - s) % r):
                    if E.mul(n, P) == Q:
                        return n, ops + steps
            idx = x % L
            R = E.add(R, JP[idx])
            s = (s + jump[idx]) % r
            steps += 1
        ops += steps
    return None, ops


def mean_se(xs):
    n = len(xs)
    m = sum(xs) / n
    if n < 2:
        return m, 0.0
    var = sum((x - m) ** 2 for x in xs) / (n - 1)
    return m, math.sqrt(var / n)


def run(mode="default"):
    rng = random.Random(SEED)
    t0 = time.time()
    if mode == "fast":
        sizes, Ms, trials = [20, 24], [1, 4], 3
    else:
        sizes, Ms, trials = [26, 32, 36], [1, 4, 16], 20
    out = {"ok": True, "seed": SEED, "mode": mode}
    rows = []
    base = {}
    for bits in sizes:
        trials = 20 if bits <= 32 else 4
        inst = make_instance(bits, rng)
        if inst is None:
            continue
        p, E, P, r = inst.p, inst.E, inst.P, inst.r
        N = (r - 1) // 2 + 1
        jump = [rng.randrange(1, r) for _ in range(32)]
        JP = [E.mul(c, P) for c in jump]
        # single-target baseline: plain x-collision rho
        bops = []
        solved = 0
        for _ in range(trials + 1):
            n = rng.randrange(1, r)
            Q = E.mul(n, P)
            JQ = [E.mul(c, Q) for c in jump]
            seen = {}
            a, b = rng.randrange(r), rng.randrange(r)
            R = E.add(E.mul(a, P), E.mul(b, Q))
            ops = 0
            limit = 6 * isqrt(r) + 400
            while ops < limit:
                if R is None:
                    a, b = rng.randrange(r), rng.randrange(r)
                    R = E.add(E.mul(a, P), E.mul(b, Q))
                    seen = {}
                    continue
                x, y = R
                prev = seen.get(x)
                if prev is not None:
                    a2, b2, _ = prev
                    db = (b - b2) % r
                    sb = (b + b2) % r
                    cands = []
                    if db:
                        cands.append((a2 - a) * pow(db, -1, r) % r)
                    if sb:
                        cands.append((-(a + a2)) * pow(sb, -1, r) % r)
                    for k in cands:
                        if E.mul(k, P) == Q:
                            bops.append(ops)
                            solved += 1
                            break
                    else:
                        a, b = rng.randrange(r), rng.randrange(r)
                        R = E.add(E.mul(a, P), E.mul(b, Q))
                        seen = {}
                        continue
                    break
                seen[x] = (a, b, y)
                idx = x % 64
                if idx < 32:
                    R = E.add(R, JP[idx])
                    a = (a + jump[idx]) % r
                else:
                    R = E.add(R, JQ[idx - 32])
                    b = (b + jump[idx - 32]) % r
                ops += 1
        bm = sum(bops) / len(bops) if bops else float("nan")
        base[bits] = {
            "r": r,
            "N": N,
            "plain_rho_ops": round(bm, 1),
            "plain_over_sqrt_r": round(bm / math.sqrt(r), 4),
            "solved": solved,
            "trials": trials + 1,
        }
        targets = []
        for _ in range(max(Ms)):
            n = rng.randrange(1, r)
            targets.append((n, E.mul(n, P)))
        for M in Ms:
            want = int(math.sqrt(M * N))
            D = min(max(want, 8), DCAP)
            design = "optimal" if D == want else "capped"
            totals, tables, per_t = [], [], []
            ok_trials = 0
            for _t in range(trials):
                table, tb = build_table(E, P, r, D, rng, jump, JP, N)
                acc = tb
                good = True
                for (n, Q) in targets[:M]:
                    got, ops = solve_with_table(E, P, Q, r, table, rng, jump, JP, N)
                    acc += ops
                    if got != n:
                        good = False
                totals.append(acc)
                tables.append(tb)
                per_t.append((acc - tb) / M)
                ok_trials += int(good)
            tb_m, _ = mean_se(tables)
            mt, se = mean_se(totals)
            pt, _ = mean_se(per_t)
            pred = tb_m + M * (N / D)
            rows.append({
                "bits": bits,
                "M": M,
                "D": D,
                "design": design,
                "N": N,
                "trials": trials,
                "table_ops": round(tb_m, 1),
                "table_over_D": round(tb_m / D, 4),
                "total_mean_ops": round(mt, 1),
                "total_se": round(se, 1),
                "pred_corrected": round(pred, 1),
                "total_over_pred": round(mt / pred, 4),
                "total_over_2sqrtMN": round(mt / (2 * math.sqrt(M * N)), 4),
                "total_over_sqrt_Mr": round(mt / math.sqrt(M * r), 4),
                "per_target_mean_ops": round(pt, 1),
                "pred_per_target_N_over_D": round(N / D, 1),
                "per_target_over_pred": round(pt / (N / D), 4),
                "ratio_vs_independent_rho": round(mt / (M * bm), 4) if bm == bm else None,
                "all_solved_trials": ok_trials,
            })
    out["rows"] = rows
    out["baselines"] = base
    ok = all(r_["all_solved_trials"] == r_["trials"] for r_ in rows) and len(rows) >= 6
    opt = [r_ for r_ in rows if r_["design"] == "optimal"]
    out["verdict"] = {
        "all_cells_solved": bool(ok),
        "three_sizes": bool(len(set(r_["bits"] for r_ in rows)) >= 3),
        "plain_rho_near_sqrt_pi_over_2_over_sqrt2": bool(
            all(0.7 <= b["plain_over_sqrt_r"] <= 1.15 for b in base.values())
        ),
        "optimal_cells_within_35pct_of_2sqrtMN": bool(
            opt and all(abs(r_["total_over_2sqrtMN"] - 1) <= 0.35 for r_ in opt)
        ),
        "break_even_reached": bool(
            any(r_["ratio_vs_independent_rho"] is not None and r_["ratio_vs_independent_rho"] < 1.0
                for r_ in rows)
        ),
    }
    out["elapsed_s"] = round(time.time() - t0, 2)
    return out


if __name__ == "__main__":
    mode = "fast" if "--fast" in sys.argv else "default"
    print(PREFIX + json.dumps(run(mode), sort_keys=True))

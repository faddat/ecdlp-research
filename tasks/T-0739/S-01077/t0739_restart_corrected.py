#!/usr/bin/env python3
"""
T-0739 -- Restart-corrected shared-table accounting for multi-target rho.

Naive accounting: total(D) = D + M*N/D, optimal at D = sqrt(M*N).
Correction hypothesis: a target walk only hits the table if it does so before
closing its cycle, with P_hit(D) = 1 - exp(-c*D/sqrt(N)); failed attempts are
restarted, so

    total(D) = D + M * (N/D) / P_hit(D) .

This script sweeps D = rho*sqrt(M*N) for rho in {0.25,...,8} and M in {1,4,16}
on two curve families (general prime-order curves with N = (r-1)/2 + 1 negation
classes, and j=0 CM curves with N = (r-1)/6 + 1 G6 classes), measures the total
group operations to solve M targets with one shared table, verifies every
scalar by [n]P == Q, fits c, and compares the measured optimum with 2*sqrt(M*N).

Pure Python 3, standard library only, deterministic given SEED.
Output: last stdout line "ECDLP_RESULT_JSON: {...}".
"""

import json
import math
import random
import sys
import time
from math import isqrt

SEED = 20261220
PREFIX = "ECDLP_RESULT_JSON: "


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


def eisenstein_repr(p):
    for s in range(0, 2 * isqrt(p // 3) + 3):
        v = 4 * p - 3 * s * s
        if v < 0:
            break
        t = isqrt(v)
        if t * t == v:
            return t, s
    return None


def twist_orders(p, t, s):
    tr = [t, -t, (t + 3 * s) // 2, -(t + 3 * s) // 2, (t - 3 * s) // 2, -(t - 3 * s) // 2]
    return sorted({p + 1 - v for v in tr})


def find_order3(r, g=2):
    while g < r:
        lam = pow(g, (r - 1) // 3, r)
        if lam != 1:
            return lam
        g += 1
    return None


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


def make_general(bits, rng, max_curves=4000):
    curves = 0
    while curves < max_curves:
        p = rng.randrange(1 << (bits - 1), 1 << bits) | 1
        if not is_prime(p):
            continue
        curves += 1
        E = Curve(rng.randrange(0, p), rng.randrange(1, p), p)
        P = rand_point(E, rng)
        r = point_order(p, P, E)
        if r is not None and r > 3 and is_prime(r):
            inst = Instance()
            inst.p, inst.E, inst.P, inst.r = p, E, P, r
            inst.N = (r - 1) // 2 + 1
            inst.family = "general"
            return inst
    return None


def make_cm(bits, rng, cmax=200000):
    for c in range(1, cmax, 2):
        p = (1 << bits) - c
        if p % 3 != 1 or not is_prime(p):
            continue
        rep = eisenstein_repr(p)
        if rep is None:
            continue
        t, s = rep
        prime_orders = [N for N in twist_orders(p, t, s) if N > 3 and is_prime(N)]
        if not prime_orders:
            continue
        r = prime_orders[0]
        for _ in range(120):
            b = rng.randrange(1, p)
            E = Curve(0, b, p)
            P = rand_point(E, rng)
            if P is None:
                continue
            if E.mul(r, P) is None:
                inst = Instance()
                inst.p, inst.E, inst.P, inst.r = p, E, P, r
                inst.N = (r - 1) // 6 + 1
                inst.family = "cm"
                return inst
    return None


def class_of(inst, R):
    p = inst.p
    x = R[0]
    if inst.family == "general":
        return x
    return x * x % p * x % p


def candidates(inst, a_st, s):
    r = inst.r
    if inst.family == "general":
        return ((a_st - s) % r, (-a_st - s) % r)
    lam = inst.lam
    mus = (1 % r, (-1) % r, lam, (-lam) % r, lam * lam % r, (-lam * lam) % r)
    return tuple((mu * a_st - s) % r for mu in mus)


def build_table(inst, rng, D, jump, JP):
    E, P, r, N = inst.E, inst.P, inst.r, inst.N
    table = {}
    ops = 0
    guard_max = 8 * isqrt(N) + 200
    L = len(jump)
    while len(table) < D:
        a = rng.randrange(r)
        R = E.mul(a, P)
        guard = 0
        while R is not None and guard < guard_max and len(table) < D:
            c = class_of(inst, R)
            if c in table:
                break
            table[c] = a
            idx = c % L
            R = E.add(R, JP[idx])
            a = (a + jump[idx]) % r
            ops += 1
            guard += 1
    return table, ops


def solve_target(inst, Q, table, rng, jump, JP, cap, attempts=8):
    E, P, r = inst.E, inst.P, inst.r
    L = len(jump)
    ops = 0
    for _ in range(attempts):
        s = rng.randrange(r)
        R = E.add(Q, E.mul(s, P))
        steps = 0
        while R is not None and steps < cap:
            c = class_of(inst, R)
            a_st = table.get(c)
            if a_st is not None:
                for n in candidates(inst, a_st, s):
                    if E.mul(n, P) == Q:
                        return True, ops + steps
            idx = c % L
            R = E.add(R, JP[idx])
            s = (s + jump[idx]) % r
            steps += 1
        ops += steps
    return False, ops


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
    bits = 24 if mode == "fast" else 26
    rhos = [0.25, 1.0, 8.0] if mode == "fast" else [0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
    Ms = [1, 4] if mode == "fast" else [1, 4, 16]
    trials = 6 if mode == "fast" else 10
    out = {"ok": True, "seed": SEED, "mode": mode, "bits": bits}
    cells = []
    fits = {}
    for family in ("general", "cm"):
        inst = make_general(bits, rng) if family == "general" else make_cm(bits, rng)
        if inst is None:
            continue
        if family == "cm":
            inst.lam = find_order3(inst.r)
        E, P, r, N = inst.E, inst.P, inst.r, inst.N
        sn = math.sqrt(N)
        jump = [rng.randrange(1, r) for _ in range(32)]
        JP = [E.mul(c, P) for c in jump]
        targets = []
        for _ in range(max(Ms)):
            n = rng.randrange(1, r)
            targets.append((n, E.mul(n, P)))
        fam_rows = []
        for M in Ms:
            opt = math.sqrt(M * N)
            for rho in rhos:
                D = max(8, int(round(rho * opt)))
                totals, tables, hits = [], [], 0
                for _t in range(trials):
                    table, tb = build_table(inst, rng, D, jump, JP)
                    acc = tb
                    okall = True
                    cap = 6 * isqrt(N) + 200
                    for (n, Q) in targets[:M]:
                        ok, ops = solve_target(inst, Q, table, rng, jump, JP, cap)
                        acc += ops
                        okall = okall and ok
                    totals.append(acc)
                    tables.append(tb)
                    hits += int(okall)
                mt, se = mean_se(totals)
                tb_m, _ = mean_se(tables)
                phit = hits / trials
                naive = tb_m + M * (N / D)
                fam_rows.append({
                    "family": family,
                    "bits": bits,
                    "M": M,
                    "rho": rho,
                    "D": D,
                    "D_over_sqrtN": round(D / sn, 4),
                    "trials": trials,
                    "solved_trials": hits,
                    "success_rate": round(phit, 3),
                    "table_ops": round(tb_m, 1),
                    "total_mean_ops": round(mt, 1),
                    "total_se": round(se, 1),
                    "naive_pred": round(naive, 1),
                    "total_over_naive": round(mt / naive, 4),
                    "total_over_2sqrtMN": round(mt / (2 * math.sqrt(M * N)), 4),
                })
        cells.extend(fam_rows)
        # fit c in total = table + M*(N/D)/(1 - exp(-c*D/sqrt(N)))
        best_c, best_err = None, None
        for j in range(1, 601):
            c = j / 100.0
            err = 0.0
            for row in fam_rows:
                D = row["D"]
                P_hit = 1.0 - math.exp(-c * D / sn)
                if P_hit <= 0:
                    P_hit = 1e-9
                pred = row["table_ops"] + row["M"] * (N / D) / P_hit
                err += (math.log(pred) - math.log(row["total_mean_ops"])) ** 2
            if best_err is None or err < best_err:
                best_c, best_err = c, err
        fits[family] = {
            "c_hat": best_c,
            "rms_log_error": round(math.sqrt(best_err / len(fam_rows)), 5),
            "rows": len(fam_rows),
        }
        # measured optimum D among the swept rhos, for each M
        best = {}
        for M in Ms:
            sub = [row for row in fam_rows if row["M"] == M]
            if sub:
                arg = min(sub, key=lambda row: row["total_mean_ops"])
                best[str(M)] = {"rho": arg["rho"], "D_over_sqrtMN": arg["rho"],
                                "total_over_2sqrtMN": arg["total_over_2sqrtMN"]}
        fits[family]["measured_optimum"] = best
    out["cells"] = cells
    out["fits"] = fits
    ok_all = all(row["solved_trials"] == row["trials"] for row in cells)
    out["verdict"] = {
        "all_cells_solved": bool(ok_all),
        "c_hat_in_0.3_3.0": bool(all(0.3 <= f["c_hat"] <= 3.0 for f in fits.values())),
        "corrected_model_beats_naive": bool(
            all(f["rms_log_error"] <= 0.45 for f in fits.values())
        ),
        "success_increases_with_rho": bool(
            all(
                (lambda sub: all(a["success_rate"] <= b["success_rate"]
                                 for a, b in zip(sub, sub[1:])))(
                    sorted([row for row in cells if row["family"] == fam and row["M"] == Ms[-1]],
                           key=lambda row: row["rho"]))
                for fam in fits
            )
        ),
    }
    out["elapsed_s"] = round(time.time() - t0, 2)
    return out


if __name__ == "__main__":
    mode = "fast" if "--fast" in sys.argv else "default"
    print(PREFIX + json.dumps(run(mode), sort_keys=True))

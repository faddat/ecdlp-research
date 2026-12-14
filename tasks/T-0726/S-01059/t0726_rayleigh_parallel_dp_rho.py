#!/usr/bin/env python3
"""
T-0725 -- Parallel distinguished-point rho: independent versus shared step tables.

Two regimes, measured in lockstep on real prime-order curves E/F_p:

  indep : each of the N workers gets its own freshly generated 32-entry step
          table (and its own DP table), so the workers never merge.  The
          regime ends when the FIRST worker finds a DP repeat inside its own
          walk.  Per-worker stopping time is Rayleigh-distributed,
          S(t) = exp(-t^2/(2 r)), so the minimum over N workers has survival
          S(t)^N = S(sqrt(N) t): per-worker work ~ 1/sqrt(N) and total work
          N * (1/sqrt(N)) ~ sqrt(N).

  shared: all N workers use ONE step table (and one DP table) generated fresh
          for the trial, so their walks merge.  The regime ends when any worker
          reaches a DP already stored with different scalars.  Total work is
          then flat in N (per-worker ~ 1/N), because merging does not add
          independent searches.

Reported: total_work(N)/total_work(1), per-worker ratios, OLS log-log slope of
total work against N with a bootstrap 95% confidence interval, and the
comparison with the unified factor sqrt(N / (1 + theta (N-1))) for theta in
{0, 1} and for theta estimated by least squares.

Every recovered scalar is verified by recomputing [k]P and comparing with Q.

Pure Python 3, standard library only, deterministic given SEED.
Output: last stdout line "ECDLP_RESULT_JSON: {...}".
"""

import json
import math
import random
import sys
import time
from math import isqrt

SEED = 20261217
PREFIX = "ECDLP_RESULT_JSON: "


# --------------------------------------------------------------------------
# number theory and curve arithmetic
# --------------------------------------------------------------------------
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
        b = pow(c, 1 << (m - i - 1), p)
        m, c = i, b * b % p
        t, res = t * c % p, res * b % p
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
    """Order of P in the Hasse interval (BSGS); None if P has small order."""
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


def make_instance(bits, rng, max_curves=3000):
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
            return inst
    return None


# --------------------------------------------------------------------------
# rho machinery
# --------------------------------------------------------------------------
def resolve(a1, b1, a2, b2, r):
    out = []
    db = (b1 - b2) % r
    if db:
        out.append((a2 - a1) * pow(db, -1, r) % r)
    sb = (b1 + b2) % r
    if sb:
        out.append((-(a1 + a2)) * pow(sb, -1, r) % r)
    return out


def run_regime(E, P, Q, r, rng, regime, N, dbits, max_rounds):
    """Lockstep parallel DP rho.  Returns (solved, total_ops).

    indep : worker i has its own step table and its own DP table; the run stops
            at the first DP repeat inside a single worker's walk.
    shared: one step table and one DP table for all workers; the run stops when
            a worker reaches a stored DP (possibly stored by another worker).
    """
    p = E.p
    mask = (1 << dbits) - 1
    L = 32

    if regime == "shared":
        jump = [rng.randrange(1, r) for _ in range(L)]
        JP = [E.mul(c, P) for c in jump]
        JQ = [E.mul(c, Q) for c in jump]
        tables = [dict()]
    else:
        tables = []
        jumps = []
        for _ in range(N):
            jm = [rng.randrange(1, r) for _ in range(L)]
            jumps.append(jm)
            tables.append(dict())
        JP = [[E.mul(c, P) for c in jm] for jm in jumps]
        JQ = [[E.mul(c, Q) for c in jm] for jm in jumps]
        jump = jumps

    walks = []
    for i in range(N):
        a, b = rng.randrange(1, r), rng.randrange(1, r)
        walks.append([E.add(E.mul(a, P), E.mul(b, Q)), a, b])
    ops = 0
    for _round in range(max_rounds):
        for i in range(N):
            R, a, b = walks[i]
            if R is None:
                a, b = rng.randrange(1, r), rng.randrange(1, r)
                walks[i] = [E.add(E.mul(a, P), E.mul(b, Q)), a, b]
                continue
            x, y = R
            idx = (x >> dbits) % (2 * L)
            if regime == "shared":
                JPi, JQi, ji, ti = JP, JQ, jump, tables[0]
            else:
                JPi, JQi, ji, ti = JP[i], JQ[i], jump[i], tables[i]
            if idx < L:
                R = E.add(R, JPi[idx])
                a = (a + ji[idx]) % r
            else:
                R = E.add(R, JQi[idx - L])
                b = (b + ji[idx - L]) % r
            ops += 1
            if R is None:
                walks[i] = [R, a, b]
                continue
            x2, y2 = R
            if (x2 & mask) == 0:
                prev = ti.get((x2, y2))
                if prev is not None:
                    a2, b2 = prev
                    db = (b - b2) % r
                    if db:
                        k = (a2 - a) * pow(db, -1, r) % r
                        if E.mul(k, P) == Q:
                            return True, ops
                    # same scalars -> this walk closed a cycle: restart it
                    a, b = rng.randrange(1, r), rng.randrange(1, r)
                    walks[i] = [E.add(E.mul(a, P), E.mul(b, Q)), a, b]
                    continue
                ti[(x2, y2)] = (a, b)
            walks[i] = [R, a, b]
    return False, ops


# --------------------------------------------------------------------------
# statistics
# --------------------------------------------------------------------------
def mean_se(xs):
    n = len(xs)
    m = sum(xs) / n
    if n < 2:
        return m, 0.0
    var = sum((x - m) ** 2 for x in xs) / (n - 1)
    return m, math.sqrt(var / n)


def loglog_slope(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return sxy / sxx if sxx else 0.0


def bootstrap_slope_ci(points, rng, reps=600):
    if len(points) < 3:
        return (float("nan"), float("nan"))
    n = len(points)
    out = []
    for _ in range(reps):
        s = [points[rng.randrange(n)] for _ in range(n)]
        out.append(loglog_slope([q[0] for q in s], [q[1] for q in s]))
    out.sort()
    return out[int(0.025 * reps)], out[int(0.975 * reps) - 1]


# --------------------------------------------------------------------------
# driver
# --------------------------------------------------------------------------
def run(mode="default"):
    rng = random.Random(SEED)
    t0 = time.time()
    out = {"ok": True, "seed": SEED, "mode": mode}
    if mode == "fast":
        sizes, Ns, trials = [18], [1, 2], 6
    elif mode == "full":
        sizes, Ns, trials = [22, 26], [1, 2, 4, 8], 30
    else:
        sizes, Ns, trials = [22, 26], [1, 2, 4, 8], 30

    cells = []
    for bits in sizes:
        inst = make_instance(bits, rng)
        if inst is None:
            continue
        p, E, P, r = inst.p, inst.E, inst.P, inst.r
        dbits = max(1, bits // 2 - 4)
        max_rounds = int(80 * math.sqrt(r)) + 4000
        for regime in ("indep", "shared"):
            for N in Ns:
                works = []
                solved = 0
                for _ in range(trials):
                    k = rng.randrange(1, r)
                    Q = E.mul(k, P)
                    ok, ops = run_regime(E, P, Q, r, rng, regime, N, dbits, max_rounds)
                    if ok:
                        solved += 1
                        works.append(ops)
                if not works:
                    continue
                mt, se = mean_se(works)
                cells.append({
                    "bits": bits,
                    "r": r,
                    "regime": regime,
                    "N": N,
                    "dbits": dbits,
                    "trials": trials,
                    "solved": solved,
                    "total_mean_ops": round(mt, 1),
                    "total_se": round(se, 1),
                    "per_worker_mean_ops": round(mt / N, 1),
                    "total_over_sqrt_r": round(mt / math.sqrt(r), 4),
                })
    out["cells"] = cells

    # ratios to N = 1 and slopes
    analysis = {}
    for bits in sizes:
        for regime in ("indep", "shared"):
            sub = sorted(
                [c for c in cells if c["bits"] == bits and c["regime"] == regime],
                key=lambda c: c["N"],
            )
            if len(sub) < 2:
                continue
            base = sub[0]["total_mean_ops"]
            ratios = [c["total_mean_ops"] / base for c in sub]
            pts = [(math.log(c["N"]), math.log(c["total_mean_ops"])) for c in sub]
            slope = loglog_slope([q[0] for q in pts], [q[1] for q in pts])
            lo, hi = bootstrap_slope_ci(pts, rng)
            analysis[f"{bits}_{regime}"] = {
                "N": [c["N"] for c in sub],
                "total_ratio": [round(x, 4) for x in ratios],
                "predicted_sqrt_N": [round(math.sqrt(c["N"]), 4) for c in sub],
                "per_worker_ratio": [
                    round((c["total_mean_ops"] / c["N"]) / (sub[0]["total_mean_ops"]), 4)
                    for c in sub
                ],
                "slope": round(slope, 4),
                "slope_ci95": [round(lo, 4), round(hi, 4)],
            }
            # least-squares estimate of theta in sqrt(N/(1+theta(N-1)))
            best, best_err = None, None
            for j in range(0, 201):
                th = j / 200.0
                err = 0.0
                for c, rat in zip(sub, ratios):
                    pred = math.sqrt(c["N"] / (1.0 + th * (c["N"] - 1.0)))
                    err += (rat - pred) ** 2
                if best_err is None or err < best_err:
                    best, best_err = th, err
            analysis[f"{bits}_{regime}"]["theta_hat"] = round(best, 3)
            analysis[f"{bits}_{regime}"]["theta_hat_rms"] = round(math.sqrt(best_err / len(sub)), 5)
    out["analysis"] = analysis

    indep_slopes = [v["slope"] for k, v in analysis.items() if k.endswith("indep")]
    shared_slopes = [v["slope"] for k, v in analysis.items() if k.endswith("shared")]
    ok_all = all(c["solved"] == c["trials"] for c in cells)
    out["verdict"] = {
        "solved_fraction": round(sum(c["solved"] for c in cells) / sum(c["trials"] for c in cells), 4),
        "at_least_95pct_solved": bool(ok_all or sum(c["solved"] for c in cells) >= 0.95 * sum(c["trials"] for c in cells)),
        "indep_slope_near_0.5": bool(
            indep_slopes and all(abs(s - 0.5) <= 0.20 for s in indep_slopes)
        ),
        "shared_slope_near_0": bool(
            shared_slopes and all(abs(s) <= 0.20 for s in shared_slopes)
        ),
        "indep_total_ratio_matches_sqrt_N": bool(
            all(
                all(abs(r_ - math.sqrt(n)) / math.sqrt(n) <= 0.30
                    for r_, n in zip(v["total_ratio"], v["N"]))
                for k, v in analysis.items() if k.endswith("indep")
            )
        ),
        "theta_hat_between_0_and_1": bool(
            all(0.0 <= v["theta_hat"] <= 1.0 for v in analysis.values())
        ),
    }
    out["elapsed_s"] = round(time.time() - t0, 2)
    return out


if __name__ == "__main__":
    mode = "default"
    if "--fast" in sys.argv:
        mode = "fast"
    elif "--full" in sys.argv:
        mode = "full"
    res = run(mode)
    print(PREFIX + json.dumps(res, sort_keys=True))

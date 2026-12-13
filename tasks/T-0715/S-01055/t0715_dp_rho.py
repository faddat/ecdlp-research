#!/usr/bin/env python3
"""
T-0715 -- Distribution and DP-density law of distinguished-point Pollard rho
work constants on prime-order curves.

For each bit size and each DP density d we run independent distinguished-point
r-adding Pollard rho solves on a prime-order curve E/F_p : y^2 = x^3 + a x + b
and record the number of group operations ("work") until a distinguished-point
collision yields the discrete logarithm.  Every recovered scalar k is verified
by recomputing [k]P and comparing with Q.

Reported per cell: median, mean, p10, p90 of c = work / sqrt(r), the spread of
log c, and the comparison with the generic-group constant sqrt(pi/2) = 1.2533
and with the distinguished-point overhead model 2^d / sqrt(r).

Pure Python 3, standard library only, deterministic given SEED.

Usage:
    python3 t0715_dp_rho.py            # default cell set (24, 32, 40 bit)
    python3 t0715_dp_rho.py --fast     # smoke configuration
    python3 t0715_dp_rho.py --full     # adds the 48-bit cells
Output ends with one line "ECDLP_RESULT_JSON: {...}".
"""

import json
import math
import random
import sys
import time
from math import isqrt

SEED = 20261215
PREFIX = "ECDLP_RESULT_JSON: "
THEORY = math.sqrt(math.pi / 2.0)  # 1.2533...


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
        bpow = pow(c, 1 << (m - i - 1), p)
        m, c = i, bpow * bpow % p
        t, res = t * c % p, res * bpow % p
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


# --------------------------------------------------------------------------
# prime-order instance search
def point_order(p, P, E):
    """Order of P inside the Hasse interval [p+1-2sqrt(p), p+1+2sqrt(p)] (BSGS).

    Returns None when P's order is not in that interval (e.g. P has small order
    on a curve with composite group order), in which case the curve is skipped.
    """
    s = isqrt(4 * p) + 4
    lo = max(3, p + 1 - s)
    hi = p + 1 + s
    span = hi - lo + 1
    m = isqrt(span) + 1
    # [k]P = O  <=>  [i*m]P = -[lo]P - [j]P  with k = lo + i*m + j
    negP = E.neg(P)
    baby = {}
    Q = E.neg(E.mul(lo, P))
    for j in range(m):
        if Q is not None:
            baby.setdefault(Q[0], []).append(j)
        Q = E.add(Q, negP)
    step = E.mul(m, P)
    cur = None                      # [0]P
    for i in range(m + 1):
        if cur is not None:
            for j in baby.get(cur[0], ()):
                k = lo + i * m + j
                if 3 < k <= hi and E.mul(k, P) is None:
                    return k
        cur = step if cur is None else E.add(cur, step)
    return None



# --------------------------------------------------------------------------
class Instance:
    pass


def make_instance(bits, rng, max_curves=4000):
    """Find a prime p ~ 2^bits and E/F_p with #E(F_p) prime."""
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
        # a prime r with [r]P = O forces #E = r by the Hasse bound
        if r is not None and r > 3 and is_prime(r):
            inst = Instance()
            inst.p, inst.E, inst.P, inst.r = p, E, P, r
            return inst
    return None


# --------------------------------------------------------------------------
# distinguished-point rho
# --------------------------------------------------------------------------
def resolve(a1, b1, a2, b2, r):
    """Scalars k with a1 + b1*k = +-(a2 + b2*k) mod r."""
    out = []
    db = (b1 - b2) % r
    if db:
        out.append((a2 - a1) * pow(db, -1, r) % r)
    sb = (b1 + b2) % r
    if sb:
        out.append((-(a1 + a2)) * pow(sb, -1, r) % r)
    return out


def dp_rho(E, P, Q, r, rng, jump, JP, JQ, dbits, budget, T=16, variant="full_point"):
    """Parallel distinguished-point collision search (van Oorschot-Wiener).

    T walks run interleaved on a shared DP table.  A walk terminates when it
    reaches a distinguished point; the DP is stored with the walk's scalars
    (a, b) satisfying  (x, y) = [a]P + [b]Q, and the walk restarts from a fresh
    random point.  Two walks that merge follow the same path and therefore reach
    the same DP, which is the collision that yields the discrete logarithm.

    Work counts every group addition, including all restarts and all steps taken
    after a merge (the distinguished-point overhead).

    variant="full_point": exact point keys (generic constant sqrt(pi/2)).
    variant="x_only":     x-coordinate keys, i.e. modulo the negation map.
    """
    mask = (1 << dbits) - 1
    L = len(jump)
    table = {}

    def new_walk():
        a = rng.randrange(1, r)
        b = rng.randrange(1, r)
        return [E.add(E.mul(a, P), E.mul(b, Q)), a, b]

    walks = [new_walk() for _ in range(T)]
    ops = 0
    while ops < budget:
        for i in range(T):
            R, a, b = walks[i]
            if R is None:
                walks[i] = new_walk()
                continue
            x, y = R
            idx = (x >> dbits) % (2 * L)
            if idx < L:
                R = E.add(R, JP[idx])
                a = (a + jump[idx]) % r
            else:
                R = E.add(R, JQ[idx - L])
                b = (b + jump[idx - L]) % r
            ops += 1
            if R is None:
                walks[i] = new_walk()
                continue
            x2, y2 = R
            if (x2 & mask) == 0:
                if variant == "full_point":
                    key = (x2, y2)
                    prev = table.get(key)
                    if prev is not None:
                        a2, b2 = prev
                        db = (b - b2) % r
                        if db:
                            k = (a2 - a) * pow(db, -1, r) % r
                            if E.mul(k, P) == Q:
                                return k, ops
                        elif a2 == a:          # the walk is cycling
                            walks[i] = new_walk()
                            continue
                    else:
                        table[key] = (a, b)
                else:
                    prev = table.get(x2)
                    if prev is not None:
                        a2, b2 = prev
                        for k in resolve(a, b, a2, b2, r):
                            if E.mul(k, P) == Q:
                                return k, ops
                        if (a2, b2) == (a, b):
                            walks[i] = new_walk()
                            continue
                    else:
                        table[x2] = (a, b)
                walks[i] = [R, a, b]
            else:
                walks[i] = [R, a, b]
            if ops >= budget:
                break
    return None, ops


# --------------------------------------------------------------------------
# statistics
# --------------------------------------------------------------------------
def quantile(sorted_xs, q):
    if not sorted_xs:
        return float("nan")
    pos = q * (len(sorted_xs) - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return sorted_xs[lo]
    return sorted_xs[lo] + (sorted_xs[hi] - sorted_xs[lo]) * (pos - lo)


def stats(xs):
    ys = sorted(xs)
    n = len(ys)
    mean = sum(ys) / n
    var = sum((x - mean) ** 2 for x in ys) / (n - 1) if n > 1 else 0.0
    logs = [math.log(x) for x in ys if x > 0]
    lmean = sum(logs) / len(logs)
    lvar = sum((x - lmean) ** 2 for x in logs) / (len(logs) - 1) if len(logs) > 1 else 0.0
    return {
        "median": quantile(ys, 0.5),
        "mean": mean,
        "se": math.sqrt(var / n),
        "p10": quantile(ys, 0.10),
        "p90": quantile(ys, 0.90),
        "log_mean": math.exp(lmean),
        "log_sigma": math.sqrt(lvar),
    }


# --------------------------------------------------------------------------
# driver
# --------------------------------------------------------------------------
def run(mode="default"):
    rng = random.Random(SEED)
    t0 = time.time()
    out = {"ok": True, "seed": SEED, "mode": mode}
    # cell plan: bit size -> DP-window offsets from the van Oorschot-Wiener rule
    #   d0 = floor(bits/2) - log2(T) - 3   with T = 16 parallel walks
    # offsets 0,1,2 halve the density twice; offset 6 is the "d far too large"
    # regime where T*2^d >> sqrt(r) and the 6-9x inflation is expected.
    if mode == "fast":
        plan, trials, T = {16: [0, 2], 20: [0, 2]}, 8, 16
    elif mode == "full":
        plan, trials, T = {24: [0, 1, 2, 6], 32: [0, 1, 2, 6], 40: [0, 1, 2, 6]}, 24, 16
    else:
        plan, trials, T = {24: [0, 1, 2, 6], 32: [0, 1, 2]}, 24, 16

    cells = []
    for bits in sorted(plan):
        inst = make_instance(bits, rng)
        if inst is None:
            continue
        p, E, P, r = inst.p, inst.E, inst.P, inst.r
        L = 32
        jump = [rng.randrange(1, r) for _ in range(L)]
        JP = [E.mul(c, P) for c in jump]
        d0 = max(1, bits // 2 - int(math.log2(T)) - 3)
        for off in plan[bits]:
            d = d0 + off
            works, cs, fails = [], [], 0
            budget = int(60 * math.sqrt(r) + 20 * (1 << d) + 4000)
            for _ in range(trials):
                k = rng.randrange(1, r)
                Q = E.mul(k, P)
                JQ = [E.mul(c, Q) for c in jump]
                got, ops = dp_rho(E, P, Q, r, rng, jump, JP, JQ, d, budget, T=T)
                if got != k:
                    fails += 1
                    continue
                works.append(ops)
                cs.append(ops / math.sqrt(r))
            if not cs:
                continue
            st = stats(cs)
            pred = THEORY + T * (1 << d) / math.sqrt(r)
            cells.append({
                "bits": bits,
                "p": p,
                "r": r,
                "T": T,
                "d": d,
                "d0": d0,
                "dp_prob": round(1.0 / (1 << d), 8),
                "trials": trials,
                "solved": len(cs),
                "failed": fails,
                "median_c": round(st["median"], 4),
                "mean_c": round(st["mean"], 4),
                "mean_se": round(st["se"], 4),
                "p10_c": round(st["p10"], 4),
                "p90_c": round(st["p90"], 4),
                "log_sigma": round(st["log_sigma"], 4),
                "median_ops": round(st["median"] * math.sqrt(r), 1),
                "pred_generic": round(THEORY, 4),
                "pred_with_dp_overhead": round(pred, 4),
                "ratio_to_pred": round(st["median"] / pred, 4),
                "inflation_vs_generic": round(st["median"] / THEORY, 4),
            })
    out["cells"] = cells

    infl = {}
    for bits in sorted(set(c["bits"] for c in cells)):
        rows = sorted([c for c in cells if c["bits"] == bits], key=lambda c: c["d"])
        if len(rows) >= 3:
            infl[bits] = {
                "d": [r_["d"] for r_ in rows],
                "median_c": [r_["median_c"] for r_ in rows],
                "ratio_max_d_over_d0": round(rows[-1]["median_c"] / rows[0]["median_c"], 3),
                "predicted_ratio": round(
                    rows[-1]["pred_with_dp_overhead"] / rows[0]["pred_with_dp_overhead"], 3
                ),
            }
    out["inflation"] = infl

    ok_all = all(c["solved"] == c["trials"] for c in cells) and len(cells) >= 3
    core = [c for c in cells if c["d"] - c["d0"] <= 2]
    extreme = [c for c in cells if c["d"] - c["d0"] > 2]
    out["verdict"] = {
        "all_cells_solved_all_trials": bool(ok_all),
        "core_medians_in_1.0_2.2": bool(all(1.0 <= c["median_c"] <= 2.2 for c in core)),
        "core_median_within_20pct_of_dp_overhead_model": bool(
            all(abs(c["ratio_to_pred"] - 1) <= 0.20 for c in core)
        ),
        "log_sigma_in_0.30_0.80": bool(all(0.30 <= c["log_sigma"] <= 0.80 for c in cells)),
        "inflation_positive": bool(
            all(v["ratio_max_d_over_d0"] >= 1.0 for v in infl.values())
        ),
        "extreme_density_inflation_at_least_2x": bool(
            all(v["ratio_max_d_over_d0"] >= 2.0 for v in infl.values() if v["d"][-1] - v["d"][0] >= 5)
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

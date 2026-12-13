#!/usr/bin/env python3
"""
T-0104 -- Multi-instance (amortized) cost accounting for the j = 0 CM family

    E_b / F_p : y^2 = x^3 + b,   p = 2^k - c = 1 (mod 3),
    #E_b(F_p) = r prime (cofactor h = 1),
    phi(x, y) = (beta*x, y),  beta^3 = 1,  beta != 1,  phi^2 + phi + 1 = 0,

so that G_6 = <-1, phi> acts freely on E(F_p) \\ {O} and the class set
    { (beta^i x, +-y) : i = 0,1,2 }  <->  t = x^3  in F_p
has exactly N = (r-1)/6 + 1 elements.

Two cost axes are measured separately, as T-0104 requires:
  (A) per-instance: one target Q = [n]P.  Plain rho (collisions on x, i.e. the
      negation quotient) versus G_6-class rho (collisions on t = x^3, with
      6-candidate resolution).
  (B) multi-instance / amortized: ONE stored class table of size D reused for M
      targets on the same curve.  Total work = D + M * N/D, optimum
      D = sqrt(M*N) giving 2*sqrt(M*N); with D fixed (one preprocessing) the
      marginal per-target cost is N/D.

Everything is pure Python 3 standard library and deterministic given SEED.
Every recovered scalar n is verified against Q by recomputing [n]P.

Output: last stdout line is "ECDLP_RESULT_JSON: {...}".
"""

import json
import math
import random
import sys
import time
from math import isqrt

SEED = 20261214
PREFIX = "ECDLP_RESULT_JSON: "


# --------------------------------------------------------------------------
# elementary number theory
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
    """A square root of n mod p (odd prime p, n a nonzero QR)."""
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


def eisenstein_repr(p):
    """(t, s), s >= 0, with t^2 + 3*s^2 = 4*p; the j = 0 CM trace equation."""
    for s in range(0, 2 * isqrt(p // 3) + 3):
        v = 4 * p - 3 * s * s
        if v < 0:
            break
        t = isqrt(v)
        if t * t == v:
            return t, s
    return None


def twist_orders(p, t, s):
    """The six possible orders p + 1 - t' of the sextic twists of a j = 0 curve."""
    tr = [t, -t, (t + 3 * s) // 2, -(t + 3 * s) // 2, (t - 3 * s) // 2, -(t - 3 * s) // 2]
    return sorted({p + 1 - v for v in tr})


def find_cube_root_unity(p, g=2):
    while g < p:
        beta = pow(g, (p - 1) // 3, p)
        if beta != 1:
            return beta
        g += 1
    return None


def find_order3_element(r, g=2):
    while g < r:
        lam = pow(g, (r - 1) // 3, r)
        if lam != 1:
            return lam
        g += 1
    return None


# --------------------------------------------------------------------------
# elliptic curve arithmetic (affine, y^2 = x^3 + b)
# --------------------------------------------------------------------------
class Curve:
    __slots__ = ("b", "p")

    def __init__(self, b, p):
        self.b = b % p
        self.p = p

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
            lam = 3 * x1 * x1 % p * pow(2 * y1, -1, p) % p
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
        return (P[1] * P[1] - P[0] ** 3 - self.b) % self.p == 0


def rand_point(E, rng):
    p = E.p
    while True:
        x = rng.randrange(p)
        v = (x * x * x + E.b) % p
        if v == 0:
            continue
        if pow(v, (p - 1) // 2, p) != 1:
            continue
        y = tonelli(v, p)
        P = (x, y)
        if E.on_curve(P):
            return P


def brute_force_order(E):
    """Exact #E(F_p) by Legendre-symbol summation (small p only)."""
    p = E.p
    n = 1
    for x in range(p):
        v = (x * x * x + E.b) % p
        if v == 0:
            n += 1
        elif pow(v, (p - 1) // 2, p) == 1:
            n += 2
    return n


# --------------------------------------------------------------------------
# family instance construction
# --------------------------------------------------------------------------
class Instance:
    pass


def make_instance(k, rng, cmax=60000):
    """p = 2^k - c prime with p = 1 mod 3, and b with #E_b(F_p) = r prime."""
    for c in range(1, cmax, 2):
        p = (1 << k) - c
        if p % 3 != 1 or not is_prime(p):
            continue
        rep = eisenstein_repr(p)
        if rep is None:
            continue
        t, s = rep
        cands = twist_orders(p, t, s)
        prime_orders = [N for N in cands if N > 3 and is_prime(N)]
        if not prime_orders:
            continue
        r = prime_orders[0]
        for _ in range(120):
            b = rng.randrange(1, p)
            E = Curve(b, p)
            P = rand_point(E, rng)
            if P is None:
                continue
            if E.mul(r, P) is None:      # r | #E and #E < 2r, hence #E = r
                inst = Instance()
                inst.k, inst.p, inst.c, inst.b, inst.r = k, p, c, b, r
                inst.E, inst.P = E, P
                inst.trace, inst.s, inst.orders = t, s, cands
                return inst
    return None


# --------------------------------------------------------------------------
# per-instance solvers
# --------------------------------------------------------------------------
def resolve_plusminus(a1, b1, a2, b2, r):
    """Scalars n with a1 + b1*n = +-(a2 + b2*n) mod r."""
    out = []
    db = (b1 - b2) % r
    if db:
        out.append((a2 - a1) * pow(db, -1, r) % r)
    sb = (b1 + b2) % r
    if sb:
        out.append((-(a1 + a2)) * pow(sb, -1, r) % r)
    return out


def plain_rho(E, P, Q, r, rng, jump, JP, JQ):
    """Plain Pollard rho; collisions on x (i.e. modulo the negation map)."""
    L = len(jump)
    xseen = {}
    a, b = rng.randrange(r), rng.randrange(r)
    R = E.add(E.mul(a, P), E.mul(b, Q))
    ops = 0
    limit = 6 * isqrt(r) + 400
    while ops < limit:
        if R is None:
            a, b = rng.randrange(r), rng.randrange(r)
            R = E.add(E.mul(a, P), E.mul(b, Q))
            xseen = {}
            continue
        x, y = R
        prev = xseen.get(x)
        if prev is not None:
            a2, b2, _y2 = prev
            for n in resolve_plusminus(a, b, a2, b2, r):
                if E.mul(n, P) == Q:
                    return n, ops
            a, b = rng.randrange(r), rng.randrange(r)
            R = E.add(E.mul(a, P), E.mul(b, Q))
            xseen = {}
            continue
        xseen[x] = (a, b, y)
        idx = x % (2 * L)
        if idx < L:
            R = E.add(R, JP[idx])
            a = (a + jump[idx]) % r
        else:
            R = E.add(R, JQ[idx - L])
            b = (b + jump[idx - L]) % r
        ops += 1
    return None, ops


def class_rho(E, P, Q, r, rng, jump, JP, JQ, mus):
    """G_6-class rho: collisions on t = x^3, 6 candidate scalars per collision."""
    L = len(jump)
    p = E.p
    seen = {}
    a, b = rng.randrange(r), rng.randrange(r)
    R = E.add(E.mul(a, P), E.mul(b, Q))
    ops = 0
    limit = 6 * isqrt(r // 6 + 1) + 400
    while ops < limit:
        if R is None:
            a, b = rng.randrange(r), rng.randrange(r)
            R = E.add(E.mul(a, P), E.mul(b, Q))
            seen = {}
            continue
        t = R[0] * R[0] % p * R[0] % p
        prev = seen.get(t)
        if prev is not None:
            a2, b2 = prev
            for mu in mus:
                den = (b - mu * b2) % r
                if den:
                    n = (mu * a2 - a) * pow(den, -1, r) % r
                    if E.mul(n, P) == Q:
                        return n, ops
            a, b = rng.randrange(r), rng.randrange(r)
            R = E.add(E.mul(a, P), E.mul(b, Q))
            seen = {}
            continue
        seen[t] = (a, b)
        idx = t % (2 * L)
        if idx < L:
            R = E.add(R, JP[idx])
            a = (a + jump[idx]) % r
        else:
            R = E.add(R, JQ[idx - L])
            b = (b + jump[idx - L]) % r
        ops += 1
    return None, ops


# --------------------------------------------------------------------------
# multi-instance shared-table campaign
# --------------------------------------------------------------------------
def build_table(E, P, r, D, rng, jump, JP, N):
    """Store D distinct classes, each with the scalar of a representative point."""
    p = E.p
    table = {}
    ops = 0
    guard_max = 8 * isqrt(N) + 200
    L = len(jump)
    while len(table) < D:
        a = rng.randrange(r)
        R = E.mul(a, P)
        guard = 0
        while R is not None and guard < guard_max:
            t = R[0] * R[0] % p * R[0] % p
            if t in table:
                break
            table[t] = a
            idx = t % L
            R = E.add(R, JP[idx])
            a = (a + jump[idx]) % r
            ops += 1
            guard += 1
    return table, ops


def solve_with_table(E, P, Q, r, table, rng, jump, JP, N, mus):
    """Walk from Q until its class is stored; 6 candidate scalars."""
    p = E.p
    L = len(jump)
    cap = 6 * isqrt(N) + 200
    ops = 0
    for _attempt in range(8):
        s = rng.randrange(r)
        R = E.add(Q, E.mul(s, P))
        steps = 0
        while R is not None and steps < cap:
            t = R[0] * R[0] % p * R[0] % p
            a_st = table.get(t)
            if a_st is not None:
                for mu in mus:
                    n = (mu * a_st - s) % r
                    if E.mul(n, P) == Q:
                        return n, ops + steps
            idx = t % L
            R = E.add(R, JP[idx])
            s = (s + jump[idx]) % r
            steps += 1
        ops += steps
    return None, ops


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def mean_se(xs):
    n = len(xs)
    m = sum(xs) / n
    if n < 2:
        return m, 0.0
    var = sum((x - m) ** 2 for x in xs) / (n - 1)
    return m, math.sqrt(var / n)


def loglog_fit(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx if sxx else 0.0
    intercept = my - slope * mx
    ss_tot = sum((y - my) ** 2 for y in ys)
    ss_res = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    return slope, math.exp(intercept), (1 - ss_res / ss_tot if ss_tot else 1.0)


# --------------------------------------------------------------------------
# driver
# --------------------------------------------------------------------------
def run(quick=False):
    rng = random.Random(SEED)
    t_start = time.time()
    out = {"ok": True, "seed": SEED, "version": 2, "mode": "quick" if quick else ("full" if "--full" in sys.argv else "default")}
    checks = {}

    # ---- (0) validate the family generator against brute-force point counting ----
    bf_rows, bf_ok = 0, 0
    for k in (8, 9, 10):
        p = None
        for c in range(1, 40, 2):
            cand = (1 << k) - c
            if cand % 3 == 1 and is_prime(cand):
                p = cand
                break
        if p is None:
            continue
        rep = eisenstein_repr(p)
        if rep is None:
            continue
        t, s = rep
        cands = set(twist_orders(p, t, s))
        for b in range(1, 5):
            n = brute_force_order(Curve(b, p))
            bf_rows += 1
            bf_ok += int(n in cands)
    checks["bruteforce_rows"] = bf_rows
    checks["bruteforce_orders_in_cm_list"] = bf_ok
    checks["bruteforce_ok"] = bf_rows > 0 and bf_ok == bf_rows

    full = "--full" in sys.argv
    ks = [20, 24] if quick else [20, 24, 28, 32]
    # Default mode is what the reproduce command runs (a few seconds of CPU);
    # --full is the benchmark configuration whose tables appear in the report.
    if quick:
        trials_single, trials_camp = 12, 6
    elif full:
        trials_single, trials_camp = 40, 20
    else:
        trials_single, trials_camp = 20, 6
    Ms_opt = [1, 2, 4, 8, 16] if quick else [1, 2, 4, 8, 16, 32]
    Ms_fix = [1, 2, 4, 8] if quick else [1, 4, 16]

    instances = []
    for k in ks:
        inst = make_instance(k, rng)
        if inst is None:
            continue
        p, r, E, P = inst.p, inst.r, inst.E, inst.P
        beta = find_cube_root_unity(p)
        lam = find_order3_element(r)
        mus = [1 % r, (-1) % r, lam, (-lam) % r, lam * lam % r, (-lam * lam) % r]
        phiP = ((beta * P[0]) % p, P[1])
        ok_phi = E.mul(lam, P) == phiP or E.mul(lam * lam % r, P) == phiP
        ok_lam = (lam * lam + lam + 1) % r == 0
        orbit = set()
        for i in range(3):
            xi = P[0] * pow(beta, i, p) % p
            orbit.add((xi, P[1]))
            orbit.add((xi, (-P[1]) % p))
        ok_orbit = len(orbit) == 6 and (r - 1) % 6 == 0
        checks[f"k{k}_phi_eigenvalue_ok"] = bool(ok_phi and ok_lam)
        checks[f"k{k}_free_orbit_of_size_6"] = bool(ok_orbit)
        checks[f"k{k}_class_count"] = (r - 1) // 6 + 1
        inst.beta, inst.lam, inst.mus = beta, lam, mus
        instances.append(inst)

    # ---- (1) per-instance baselines ----
    per_inst = {}
    for inst in instances:
        k, p, r, E, P = inst.k, inst.p, inst.r, inst.E, inst.P
        jump = [rng.randrange(1, r) for _ in range(32)]
        JP = [E.mul(c, P) for c in jump]
        samples = []
        for _ in range(trials_single):
            n = rng.randrange(1, r)
            samples.append((n, E.mul(n, P)))
        res = {}
        for label in ("plain", "class"):
            ops = []
            ok = 0
            for (n, Q) in samples:
                JQ = [E.mul(c, Q) for c in jump]
                if label == "plain":
                    got, o = plain_rho(E, P, Q, r, rng, jump, JP, JQ)
                else:
                    got, o = class_rho(E, P, Q, r, rng, jump, JP, JQ, inst.mus)
                ops.append(o)
                ok += int(got == n)
            res[label] = (mean_se(ops)[0], mean_se(ops)[1], ok)
        per_inst[k] = {
            "p": p,
            "c": inst.c,
            "b": inst.b,
            "trace": inst.trace,
            "r": r,
            "r_bits": r.bit_length(),
            "N_classes": (r - 1) // 6 + 1,
            "plain_mean_ops": round(res["plain"][0], 1),
            "plain_se": round(res["plain"][1], 1),
            "plain_over_sqrt_r": round(res["plain"][0] / math.sqrt(r), 4),
            "plain_solved": res["plain"][2],
            "class_mean_ops": round(res["class"][0], 1),
            "class_se": round(res["class"][1], 1),
            "class_over_sqrt_N": round(
                res["class"][0] / math.sqrt((r - 1) / 6 + 1), 4
            ),
            "class_solved": res["class"][2],
            "plain_over_class": round(res["plain"][0] / res["class"][0], 4),
            "trials": trials_single,
        }

    # ---- (2) multi-instance campaigns ----
    def campaign(inst, Ms, family):
        k, p, r, E, P = inst.k, inst.p, inst.r, inst.E, inst.P
        N = (r - 1) // 6 + 1
        jump = [rng.randrange(1, r) for _ in range(32)]
        JP = [E.mul(c, P) for c in jump]
        rows = []
        base = per_inst[k]["class_mean_ops"]
        for M in Ms:
            targets = []
            for _ in range(M):
                n = rng.randrange(1, r)
                targets.append((n, E.mul(n, P)))
            if family == "fixed":
                # one preprocessing of size 2*sqrt(N): online cost N/D ~ sqrt(N)/2
                D = max(8, 2 * int(round(math.sqrt(N))))
            else:
                D = max(8, int(round(math.sqrt(M * N))))
            totals, tables, per_t, all_t = [], [], [], []
            solved = 0
            for _t in range(trials_camp):
                table, tb = build_table(E, P, r, D, rng, jump, JP, N)
                total = tb
                ok_all = True
                tsum = 0
                for (n, Q) in targets:
                    got, o = solve_with_table(
                        E, P, Q, r, table, rng, jump, JP, N, inst.mus
                    )
                    total += o
                    tsum += o
                    all_t.append(o)
                    ok_all = ok_all and (got == n)
                totals.append(total)
                tables.append(tb)
                per_t.append(tsum / M)
                solved += int(ok_all)
            mt, se = mean_se(totals)
            tb_m, tb_se = mean_se(tables)
            pt_m, _ = mean_se(per_t)
            pt_med = sorted(per_t)[len(per_t) // 2]
            pl_mean, pl_se = mean_se(all_t)
            pl_med = sorted(all_t)[len(all_t) // 2]
            pred_t = N / D
            pred_corr = tb_m + M * pred_t
            rows.append({
                "k": k,
                "family": family,
                "M": M,
                "D": D,
                "N": N,
                "trials": trials_camp,
                "total_mean_ops": round(mt, 1),
                "total_se": round(se, 1),
                "pred_D_plus_MN_over_D": round(D + M * pred_t, 1),
                "total_over_2sqrtMN": round(mt / (2 * math.sqrt(M * N)), 4),
                "table_mean_ops": round(tb_m, 1),
                "table_over_D": round(tb_m / D, 4),
                "per_target_mean_ops": round(pt_m, 1),
                "per_target_median_ops": round(pt_med, 1),
                "pred_per_target_N_over_D": round(pred_t, 1),
                "median_per_target_over_N_over_D": round(pt_med / pred_t, 4),
                "pooled_per_target_mean_ops": round(pl_mean, 1),
                "pooled_per_target_se": round(pl_se, 1),
                "pooled_per_target_median_ops": round(pl_med, 1),
                "pooled_median_over_N_over_D": round(pl_med / pred_t, 4),
                "ratio_vs_independent_class_rho": round(mt / (M * base), 4),
                "pred_corrected": round(pred_corr, 1),
                "total_over_pred_corrected": round(mt / pred_corr, 4),
                "all_solved_trials": solved,
            })
        return rows

    camp_opt, camp_fix = [], []
    for inst in instances:
        camp_opt += campaign(inst, Ms_opt, "opt")
        camp_fix += campaign(inst, Ms_fix, "fixed")

    # ---- (3) fits, break-even and verdicts ----
    fits = {}
    for k in per_inst:
        for fam, rows in (("opt", [c for c in camp_opt if c["k"] == k]),
                          ("fixed", [c for c in camp_fix if c["k"] == k])):
            if len(rows) < 3:
                continue
            xs = [math.log(c["M"]) for c in rows]
            ys = [math.log(c["total_mean_ops"]) for c in rows]
            slope, A, r2 = loglog_fit(xs, ys)
            fits[f"k{k}_{fam}"] = {
                "slope_vs_log_M": round(slope, 4),
                "intercept": round(A, 4),
                "r2": round(r2, 6),
                "median_per_target_over_N_over_D": round(
                    sorted(c["pooled_median_over_N_over_D"] for c in rows)[len(rows) // 2], 4
                ),
                "median_total_over_pred_corrected": round(
                    sorted(c["total_over_pred_corrected"] for c in rows)[len(rows) // 2], 4
                ),
            }

    # pooled fits across all k (the law is k-independent, so pooling is the
    # statistically efficient estimator; each k contributes its own sqrt(N) scale)
    pooled_cells = {}
    for fam, rows in (("opt", camp_opt), ("fixed", camp_fix)):
        if len(rows) < 4:
            continue
        xs = [math.log(c["M"]) for c in rows]
        ys = [math.log(c["total_mean_ops"] / math.sqrt(c["N"])) for c in rows]
        slope, A, r2 = loglog_fit(xs, ys)
        pooled_cells[fam] = {
            "slope_vs_log_M": round(slope, 4),
            "constant_at_sqrt_MN": round(A / 2.0, 4),
            "r2": round(r2, 6),
            "cells": len(rows),
        }

    breakeven = {}
    for k in per_inst:
        rows = sorted([c for c in camp_opt if c["k"] == k], key=lambda c: c["M"])
        be = None
        for row in rows:
            if row["total_mean_ops"] < row["M"] * per_inst[k]["class_mean_ops"]:
                be = row["M"]
                break
        breakeven[k] = be

    out["checks"] = checks
    out["per_instance"] = per_inst
    out["campaign_opt"] = camp_opt
    out["campaign_fixed"] = camp_fix
    out["fits"] = fits
    out["pooled_fits"] = pooled_cells
    out["breakeven_M"] = breakeven

    # pooled per-instance constants (independent instances, so pooling cuts the noise)
    def mean_of(key):
        vals = [v[key] for v in per_inst.values()]
        return round(sum(vals) / len(vals), 4)

    out["per_instance_pooled"] = {
        "plain_over_sqrt_r": mean_of("plain_over_sqrt_r"),
        "class_over_sqrt_N": mean_of("class_over_sqrt_N"),
        "plain_over_class": mean_of("plain_over_class"),
        "theory": {"plain": 1.2533 / math.sqrt(2.0), "class": 1.2533, "ratio": math.sqrt(3.0)},
    }

    def pooled(fam, key, mmin=1):
        vals = [
            row[key]
            for row in (camp_opt if fam == "opt" else camp_fix)
            if row["M"] >= mmin
        ]
        vals.sort()
        return round(sum(vals) / len(vals), 4), round(vals[len(vals) // 2], 4)

    const_mean, const_med = pooled("opt", "total_over_2sqrtMN", 8)
    corr_mean, corr_med = pooled("opt", "total_over_pred_corrected", 8)
    fixed_med_mean, fixed_med_med = pooled("fixed", "pooled_median_over_N_over_D", 1)
    ok_struct = all(
        checks.get(f"k{k}_phi_eigenvalue_ok", False)
        and checks.get(f"k{k}_free_orbit_of_size_6", False)
        for k in per_inst
    ) and checks["bruteforce_ok"]
    out["headline"] = {
        "opt_total_over_2sqrtMN_mean_M_ge_8": const_mean,
        "opt_total_over_2sqrtMN_median_M_ge_8": const_med,
        "opt_total_over_pred_corrected_mean_M_ge_8": corr_mean,
        "opt_total_over_pred_corrected_median_M_ge_8": corr_med,
        "fixed_pooled_median_per_target_over_N_over_D_mean": fixed_med_mean,
        "fixed_pooled_median_per_target_over_N_over_D_median": fixed_med_med,
        "theory": {
            "total_at_optimum": "2*sqrt(M*N)",
            "per_target_at_fixed_D": "N/D",
            "g6_factor_on_every_term": 1.0 / math.sqrt(6.0),
        },
    }
    pip = out["per_instance_pooled"]
    out["verdict"] = {
        "structure_checks_ok": bool(ok_struct),
        "all_campaign_targets_verified": bool(
            all(c["all_solved_trials"] == c["trials"] for c in camp_opt + camp_fix)
        ),
        "pooled_opt_slope_in_0.40_0.60": bool(0.40 <= pooled_cells["opt"]["slope_vs_log_M"] <= 0.60),
        "opt_total_over_pred_corrected_median_in_0.85_1.35": bool(0.85 <= corr_med <= 1.35),
        "opt_amortization_constant_in_0.9_1.6": bool(0.9 <= const_med <= 1.6),
        # a geometric hit time has mean N/D and median (ln 2) * N/D ~ 0.693 * N/D
        "pooled_median_per_target_consistent_with_ln2_N_over_D": bool(
            0.45 <= fixed_med_med <= 0.90
        ),
        "pooled_class_rho_constant_in_1.10_1.45": bool(
            1.10 <= pip["class_over_sqrt_N"] <= 1.45
        ),
        "pooled_plain_rho_constant_in_0.75_1.05": bool(
            0.75 <= pip["plain_over_sqrt_r"] <= 1.05
        ),
        "pooled_plain_over_class_near_sqrt3": bool(1.50 <= pip["plain_over_class"] <= 2.00),
        "breakeven_M_le_8": bool(
            all(v is not None and v <= 8 for v in breakeven.values())
        ),
    }
    out["elapsed_s"] = round(time.time() - t_start, 2)
    return out


if __name__ == "__main__":
    res = run(quick="--quick" in sys.argv)
    print(PREFIX + json.dumps(res, sort_keys=True))

#!/usr/bin/env python3
"""
Task T-0778: Cross-Family Multi-Target Campaign Comparison (Negation Quotient vs G6 at 20 Bits).

Implements the shared-table multi-target ECDLP campaign (M in {1, 4, 16}, 20 trials per cell,
table size D = round(sqrt(M * N)), 100% [k]P == Q verification) on:
  1. A general prime-order 20-bit Weierstrass curve y^2 = x^3 + a*x + b (a != 0, j not in {0, 1728})
     built by exact curve-order enumeration over F_p (r = largest prime factor, gcd(r, h) = 1,
     P = [n/r]*pt), using the negation quotient (N_neg = (r - 1)/2 + 1) and the exact
     two-candidate class relation (a_tab - u, -a_tab - u) mod r.
  2. A matched 20-bit j = 0 CM curve y^2 = x^3 + b (p = 1 mod 3, r = 1 mod 6) of matching order
     r ~ 2^20, using the G6 quotient (N_G6 = (r - 1)/6 + 1) and the six-candidate class relation
     (c * a_tab - u) mod r for c in {1, -1, lam, -lam, lam^2, -lam^2}.

Compares per-cell total steps, per-target steps, ratio to 2*sqrt(M*N), break-even scaling in M,
and cross-family Negation / G6 cost ratios against both the matched in-script G6 run and the
published S-01089 20-bit G6 data (N_G6 = 174,966; single-solve = 821; per-target/independent =
1.000, 0.536, 0.283 at M = 1, 4, 16; total/(2*sqrt(M*N)) in [0.97, 1.20]).

Pure Python stdlib only, deterministic (seed 20261214), fast (< 15 s), low RAM (< 100 MB).
"""

import json
import math
import random
import resource
import statistics
import sys
import time

SEED = 20261214
TRIALS = 20
M_VALUES = (1, 4, 16)
L_BRANCHES = 128

# Published S-01089 20-bit G6 reference data (N_G6 = 174,966; M in {1, 4, 16, 64})
S01089_REF = {
    "bits": 20,
    "N_G6": 174966,
    "r_G6": 6 * (174966 - 1) + 1,  # 1,049,791
    "single_solve_steps": 821.0,
    "per_target_over_single": {1: 1.000, 4: 0.536, 16: 0.283},
    "ratio_range": (0.97, 1.20),
}


# ============================================================================
# 1. Exact F_p Arithmetic & General Short-Weierstrass EC Group
# ============================================================================

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for d in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == d:
            return True
        if n % d == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factorize(n: int) -> list:
    """Return sorted list of prime factors (with multiplicity) of n."""
    factors = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            factors.append(d)
            n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        factors.append(n)
    return factors


def tonelli_shanks(n: int, p: int):
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
    return r


class GeneralWeierstrassCurve:
    """Exact short-Weierstrass elliptic curve y^2 = x^3 + a*x + b over F_p (p > 3)."""

    def __init__(self, p: int, a: int, b: int):
        self.p = p
        self.a = a % p
        self.b = b % p
        self.add_ops = 0  # counts every non-trivial EC add/double (1 F_p inv + 2-3 F_p muls)
        disc = (4 * pow(self.a, 3, p) + 27 * pow(self.b, 2, p)) % p
        if disc == 0:
            raise ValueError("Singular curve")

    def is_on_curve(self, P) -> bool:
        if P is None:
            return True
        x, y = P
        p = self.p
        return (y * y - (x * x * x + self.a * x + self.b)) % p == 0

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
            self.add_ops += 1
            # Exact general Weierstrass doubling: lam = (3*x1^2 + a) / (2*y1)
            lam = ((3 * x1 * x1 + self.a) * pow(2 * y1, -1, p)) % p
        else:
            self.add_ops += 1
            lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k: int, P):
        if k == 0 or P is None:
            return None
        if k < 0:
            P = self.neg(P)
            k = -k
        R = None
        Q = P
        while k > 0:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            k >>= 1
        return R

    def j_invariant(self) -> int:
        p = self.p
        num = (1728 * 4 * pow(self.a, 3, p)) % p
        den = (4 * pow(self.a, 3, p) + 27 * pow(self.b, 2, p)) % p
        return (num * pow(den, -1, p)) % p


def build_qr_table(p: int) -> bytearray:
    """Build exact quadratic-residue lookup table over F_p in O(p) time."""
    qr = bytearray(p)
    for y in range(1, (p + 1) // 2):
        qr[(y * y) % p] = 1
    return qr


def count_curve_order_exact(p: int, a: int, b: int, qr: bytearray) -> int:
    """Exact group order #E(F_p) by complete enumeration over all x in F_p."""
    # Count affine points + point at infinity
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif qr[rhs]:
            cnt += 2
    return cnt


def find_generator(curve: GeneralWeierstrassCurve, n: int, r: int):
    """Find a verified point P of exact prime order r via P = [n // r] * pt."""
    h = n // r
    p = curve.p
    for x in range(1, 500):
        rhs = (x * x * x + curve.a * x + curve.b) % p
        y = tonelli_shanks(rhs, p)
        if y is None or y == 0:
            continue
        pt = (x, y)
        assert curve.is_on_curve(pt)
        P = curve.mul(h, pt)
        if P is not None:
            assert curve.mul(r, P) is None, "Generator failed [r]P == O"
            return P
    raise RuntimeError("Could not find generator of order r")


def find_cube_root_of_unity(mod: int) -> int:
    """Find a primitive cube root of unity w != 1 mod `mod` (requires mod = 1 mod 3)."""
    assert (mod - 1) % 3 == 0
    for g in range(2, 200):
        w = pow(g, (mod - 1) // 3, mod)
        if w != 1 and (w * w + w + 1) % mod == 0:
            return w
    raise RuntimeError("No primitive cube root of unity found")


def build_general_20bit_curve(p: int, qr: bytearray, rng: random.Random):
    """Build a verified 20-bit general prime-order curve (a != 0, j not in {0, 1728},
    order n by exact enumeration, r = largest prime factor with h = 1, gcd(r, h) = 1)."""
    for _ in range(500):
        a = rng.randrange(1, p)
        b = rng.randrange(1, p)
        if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
            continue
        # Quick Hasse-interval prime-order filter on a random point before full enumeration
        curve = GeneralWeierstrassCurve(p, a, b)
        j = curve.j_invariant()
        if j == 0 or j == 1728 % p:
            continue
        # Exact full enumeration of #E(F_p)
        n = count_curve_order_exact(p, a, b, qr)
        if n == p:
            continue  # exclude anomalous curves
        facs = factorize(n)
        r = facs[-1]
        h = n // r
        # Require prime-order curve (h == 1) matching S-01089's ~2^20 scale
        if h == 1 and r > (1 << 19) and math.gcd(r, h) == 1 and r % 2 == 1:
            P = find_generator(curve, n, r)
            assert curve.is_on_curve(P)
            assert curve.mul(r, P) is None
            return {
                "family": "negation",
                "p": p,
                "a": a,
                "b": b,
                "j_invariant": j,
                "order_n": n,
                "r": r,
                "h": h,
                "N": (r - 1) // 2 + 1,
                "curve": curve,
                "P": P,
            }
    raise RuntimeError("Failed to find 20-bit general prime-order curve")


def build_g6_20bit_curve(p: int, qr: bytearray):
    """Build a verified 20-bit j = 0 CM curve y^2 = x^3 + b (p = 1 mod 3, r = 1 mod 6,
    exact order by enumeration, prime order h = 1) matching the same 20-bit field p."""
    assert p % 3 == 1
    w = find_cube_root_of_unity(p)
    for b in range(1, 500):
        curve = GeneralWeierstrassCurve(p, 0, b)
        n = count_curve_order_exact(p, 0, b, qr)
        if n == p:
            continue
        facs = factorize(n)
        r = facs[-1]
        h = n // r
        if h == 1 and r > (1 << 19) and r % 6 == 1 and math.gcd(r, h) == 1:
            P = find_generator(curve, n, r)
            # Determine exact eigenvalue lam such that [lam]P = (w*xP, yP)
            lam_cand = find_cube_root_of_unity(r)
            phi_P = ((w * P[0]) % p, P[1])
            assert curve.is_on_curve(phi_P)
            if curve.mul(lam_cand, P) == phi_P:
                lam = lam_cand
            else:
                lam = (lam_cand * lam_cand) % r
                assert curve.mul(lam, P) == phi_P
            assert (lam * lam + lam + 1) % r == 0
            return {
                "family": "g6",
                "p": p,
                "a": 0,
                "b": b,
                "j_invariant": 0,
                "order_n": n,
                "r": r,
                "h": h,
                "N": (r - 1) // 6 + 1,
                "w": w,
                "w2": (w * w) % p,
                "lam": lam,
                "lam2": (lam * lam) % r,
                "curve": curve,
                "P": P,
            }
    raise RuntimeError("Failed to find 20-bit j=0 G6 prime-order curve")


# ============================================================================
# 2. Quotient Class Maps & Shared-Table Multi-Target Campaign Engine
# ============================================================================

def canon_negation(P, p: int):
    """Canonical negation representative (x, min(y, p - y)) and sign in {+1, -1}."""
    if P is None:
        return None, None, 1
    x, y = P
    ny = p - y if y != 0 else 0
    if y <= ny:
        return x, (x, y), 1
    return x, (x, ny), -1


def canon_g6(P, p: int, w: int, w2: int, lam: int, lam2: int, r: int):
    """Canonical G6 representative (min(x, w*x, w^2*x), min(y, p-y)) and scalar multiplier c in G6."""
    if P is None:
        return None, None, 1
    x, y = P
    x1 = (w * x) % p
    x2 = (w2 * x) % p
    if x <= x1 and x <= x2:
        xc, cx = x, 1
    elif x1 <= x and x1 <= x2:
        xc, cx = x1, lam
    else:
        xc, cx = x2, lam2
    ny = p - y if y != 0 else 0
    if y <= ny:
        yc, cy = y, 1
    else:
        yc, cy = ny, r - 1
    key = (x * x % p) * x % p  # exact G6 invariant x^3 mod p
    c = (cx * cy) % r
    return key, (xc, yc), c


def make_step_table(curve: GeneralWeierstrassCurve, P, r: int, L: int, rng: random.Random):
    """Generate L independent random step offsets (s_i, R_i = [s_i]P)."""
    steps = []
    for _ in range(L):
        s = rng.randrange(1, r)
        R = curve.mul(s, P)
        steps.append((s, R))
    return steps


def run_campaign_trial(spec: dict, M: int, trial_seed: int):
    """
    Run one complete shared-table multi-target campaign trial for M targets:
      - Table size D = round(sqrt(M * N)) distinct equivalence classes stored as key -> scalar a_tab
        (meaning canonical class of [a_tab]P has key `key`).
      - Table built by restarted quotient r-adding walks (restarting from fresh random scalar on
        duplicate class collision) until len(table) == D.
      - For each of M random targets Q_j = [k_true]P (k_true in [1, r-1]), run restarted quotient
        walks W = [u]P + [sQ]Q_j until key(W) in table, recover k via the exact 2-candidate
        (negation) or 6-candidate (G6) class relation, and verify [k]P == Q_j.
    Returns exact step counts, restart counts, and verification tallies.
    """
    rng = random.Random(trial_seed)
    curve = spec["curve"]
    P = spec["P"]
    p = spec["p"]
    r = spec["r"]
    N = spec["N"]
    family = spec["family"]
    is_g6 = (family == "g6")
    if is_g6:
        w, w2, lam, lam2 = spec["w"], spec["w2"], spec["lam"], spec["lam2"]
        g6_mults = (1, r - 1, lam, r - lam, lam2, r - lam2)

    D = max(1, round(math.sqrt(M * N)))
    steps_tbl = make_step_table(curve, P, r, L_BRANCHES, rng)
    L = L_BRANCHES
    hash_salt = rng.getrandbits(64)

    def branch_idx(key: int) -> int:
        h = ((key ^ hash_salt) * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        return (h ^ (h >> 32)) % L

    # --- Phase 1: Build shared table of D distinct classes ---
    ops_before_build = curve.add_ops
    table = {}  # key -> a_tab (representing class of [a_tab]P)
    build_steps = 0
    build_restarts = 0
    build_collisions = 0
    # Start initial walk
    while len(table) < D:
        a_cur = rng.randrange(1, r)
        W = curve.mul(a_cur, P)
        build_restarts += 1
        if is_g6:
            key, W, c = canon_g6(W, p, w, w2, lam, lam2, r)
        else:
            key, W, c = canon_negation(W, p)
        if key is None:
            continue
        a_cur = (a_cur * c) % r
        if key in table:
            build_collisions += 1
            continue
        table[key] = a_cur
        # Walk until we hit an already-stored class or reach D
        while len(table) < D:
            idx = branch_idx(key)
            s_i, R_i = steps_tbl[idx]
            W_next = curve.add(W, R_i)
            a_next = (a_cur + s_i) % r
            build_steps += 1
            if W_next is None:
                break
            if is_g6:
                k_next, W_can, c = canon_g6(W_next, p, w, w2, lam, lam2, r)
            else:
                k_next, W_can, c = canon_negation(W_next, p)
            a_next = (a_next * c) % r
            if k_next in table:
                # Self-collision / collision with existing table: restart from fresh random point
                build_collisions += 1
                break
            table[k_next] = a_next
            key, W, a_cur = k_next, W_can, a_next

    assert len(table) == D
    build_group_ops_incl_restarts = curve.add_ops - ops_before_build

    # --- Phase 2: Solve M independent random targets against the shared table ---
    search_steps = 0
    search_group_ops_incl_restarts = 0
    target_restarts = 0
    verified_solves = 0
    per_target_steps_list = []

    for _ in range(M):
        k_true = rng.randrange(1, r)
        Q = curve.mul(k_true, P)
        ops_before_target = curve.add_ops
        t_steps = 0
        solved_k = None

        while solved_k is None:
            # Fresh random walk starting at W = [u0]P + Q
            u_cur = rng.randrange(1, r)
            sQ = 1
            W = curve.add(curve.mul(u_cur, P), Q)
            target_restarts += 1
            if W is None:
                # [u0]P + Q == O => Q == [-u0]P
                cand = (-u_cur) % r
                if curve.mul(cand, P) == Q:
                    solved_k = cand
                    break
                continue
            if is_g6:
                key, W, c = canon_g6(W, p, w, w2, lam, lam2, r)
            else:
                key, W, c = canon_negation(W, p)
            u_cur = (u_cur * c) % r
            sQ = (sQ * c) % r

            seen = set()
            while True:
                if key in table:
                    a_tab = table[key]
                    # Solve [sQ]Q + [u_cur]P = [mult * a_tab]P => Q = sQ^-1 * (mult * a_tab - u_cur) P
                    inv_sQ = pow(sQ, -1, r) if sQ != 1 else 1
                    if is_g6:
                        # Six-candidate class relation
                        for mult in g6_mults:
                            cand = ((mult * a_tab - u_cur) * inv_sQ) % r
                            if curve.mul(cand, P) == Q:
                                solved_k = cand
                                break
                    else:
                        # Exact two-candidate class relation: (a_tab - u_cur) and (-a_tab - u_cur)
                        for cand_num in ((a_tab - u_cur) % r, (-a_tab - u_cur) % r):
                            cand = (cand_num * inv_sQ) % r
                            if curve.mul(cand, P) == Q:
                                solved_k = cand
                                break
                    assert solved_k is not None, "Table collision failed exact candidate recovery"
                    break

                if key in seen:
                    # Local cycle (including fruitless 2-cycle): restart target walk cleanly
                    break
                seen.add(key)

                idx = branch_idx(key)
                s_i, R_i = steps_tbl[idx]
                W_next = curve.add(W, R_i)
                u_next = (u_cur + s_i) % r
                t_steps += 1
                if W_next is None:
                    cand = ((-u_next) * pow(sQ, -1, r)) % r
                    if curve.mul(cand, P) == Q:
                        solved_k = cand
                        break
                    break
                if is_g6:
                    k_next, W_can, c = canon_g6(W_next, p, w, w2, lam, lam2, r)
                else:
                    k_next, W_can, c = canon_negation(W_next, p)
                u_cur = (u_next * c) % r
                sQ = (sQ * c) % r
                key, W = k_next, W_can

        ops_after_target = curve.add_ops
        # Explicit end-to-end verification of every returned discrete logarithm
        assert curve.mul(solved_k, P) == Q and solved_k == k_true
        verified_solves += 1
        search_steps += t_steps
        search_group_ops_incl_restarts += (ops_after_target - ops_before_target)
        per_target_steps_list.append(t_steps)

    total_steps = build_steps + search_steps
    total_group_ops = build_group_ops_incl_restarts + search_group_ops_incl_restarts
    model = 2.0 * math.sqrt(M * N)
    return {
        "M": M,
        "D": D,
        "build_steps": build_steps,
        "build_collisions": build_collisions,
        "search_steps": search_steps,
        "total_steps": total_steps,
        "per_target_steps": total_steps / M,
        "total_group_ops_incl_restarts": total_group_ops,
        "per_target_group_ops_incl_restarts": total_group_ops / M,
        "model_2sqrtMN": model,
        "ratio_to_model": total_steps / model,
        "ratio_incl_restarts_to_model": total_group_ops / model,
        "build_restarts": build_restarts,
        "target_restarts": target_restarts,
        "verified_solves": verified_solves,
    }


def run_family_campaign(spec: dict, base_seed: int):
    """Run M in {1, 4, 16}, TRIALS = 20 trials per cell, returning summary stats."""
    cells = {}
    total_verified = 0
    total_targets = 0
    for m_idx, M in enumerate(M_VALUES):
        trials = []
        for t in range(TRIALS):
            t_seed = base_seed + 10000 * m_idx + t
            res = run_campaign_trial(spec, M, t_seed)
            trials.append(res)
            total_verified += res["verified_solves"]
            total_targets += M

        totals = [x["total_steps"] for x in trials]
        builds = [x["build_steps"] for x in trials]
        b_colls = [x["build_collisions"] for x in trials]
        searches = [x["search_steps"] for x in trials]
        per_t = [x["per_target_steps"] for x in trials]
        ratios = [x["ratio_to_model"] for x in trials]
        tot_ops = [x["total_group_ops_incl_restarts"] for x in trials]
        per_t_ops = [x["per_target_group_ops_incl_restarts"] for x in trials]
        ratios_ops = [x["ratio_incl_restarts_to_model"] for x in trials]
        b_restarts = [x["build_restarts"] for x in trials]
        t_restarts = [x["target_restarts"] for x in trials]

        mean_total = statistics.mean(totals)
        sd_total = statistics.stdev(totals)
        mean_per_t = statistics.mean(per_t)
        sd_per_t = statistics.stdev(per_t)
        mean_ratio = statistics.mean(ratios)
        sd_ratio = statistics.stdev(ratios)
        se_ratio = sd_ratio / math.sqrt(len(ratios))

        cells[M] = {
            "M": M,
            "trials": TRIALS,
            "D": trials[0]["D"],
            "model_2sqrtMN": round(trials[0]["model_2sqrtMN"], 2),
            "mean_build_steps": round(statistics.mean(builds), 2),
            "mean_build_collisions": round(statistics.mean(b_colls), 2),
            "mean_search_steps": round(statistics.mean(searches), 2),
            "mean_total_steps": round(mean_total, 2),
            "sd_total_steps": round(sd_total, 2),
            "mean_per_target_steps": round(mean_per_t, 2),
            "sd_per_target_steps": round(sd_per_t, 2),
            "mean_ratio_to_2sqrtMN": round(mean_ratio, 4),
            "se_ratio_to_2sqrtMN": round(se_ratio, 4),
            "ci95_ratio_to_2sqrtMN": [
                round(mean_ratio - 1.96 * se_ratio, 4),
                round(mean_ratio + 1.96 * se_ratio, 4),
            ],
            "mean_total_group_ops_incl_restarts": round(statistics.mean(tot_ops), 2),
            "mean_per_target_group_ops_incl_restarts": round(statistics.mean(per_t_ops), 2),
            "mean_ratio_incl_restarts_to_2sqrtMN": round(statistics.mean(ratios_ops), 4),
            "mean_build_restarts": round(statistics.mean(b_restarts), 2),
            "mean_target_restarts_per_target": round(statistics.mean(t_restarts) / M, 2),
            "verified_solves": sum(x["verified_solves"] for x in trials),
            "total_targets": M * TRIALS,
        }

    # Log-log slope of mean_total_steps vs M (theory = 0.5)
    xs = [math.log(M) for M in M_VALUES]
    ys = [math.log(cells[M]["mean_total_steps"]) for M in M_VALUES]
    xbar, ybar = statistics.mean(xs), statistics.mean(ys)
    slope = sum((x - xbar) * (y - ybar) for x, y in zip(xs, ys)) / sum((x - xbar) ** 2 for x in xs)

    # Break-even relative to M = 1 single-target cost
    single_cost = cells[1]["mean_per_target_steps"]
    for M in M_VALUES:
        cells[M]["per_target_over_single"] = round(cells[M]["mean_per_target_steps"] / single_cost, 4)

    return {
        "family": spec["family"],
        "p": spec["p"],
        "a": spec["a"],
        "b": spec["b"],
        "j_invariant": spec["j_invariant"],
        "order_n": spec["order_n"],
        "r": spec["r"],
        "h": spec["h"],
        "N": spec["N"],
        "log_log_M_exponent": round(slope, 4),
        "total_verified": total_verified,
        "total_targets": total_targets,
        "cells": cells,
    }


def main():
    t0 = time.perf_counter()

    # Use a 20-bit prime p = 1 mod 3 right at S-01089's 20-bit scale (~1,049,791)
    p = 1049797  # check primality & p = 1 mod 3
    while not (is_prime(p) and p % 3 == 1):
        p += 2

    qr = build_qr_table(p)
    rng_curve = random.Random(SEED)

    neg_spec = build_general_20bit_curve(p, qr, rng_curve)
    g6_spec = build_g6_20bit_curve(p, qr)
    t_curves = time.perf_counter() - t0

    neg_res = run_family_campaign(neg_spec, base_seed=SEED + 100000)
    g6_res = run_family_campaign(g6_spec, base_seed=SEED + 200000)

    # Cross-family comparisons
    cross = {}
    sqrt3 = math.sqrt(3.0)
    n_ratio = neg_res["N"] / g6_res["N"]
    sqrt_n_ratio = math.sqrt(n_ratio)
    sqrt_n_ratio_s01089 = math.sqrt(neg_res["N"] / S01089_REF["N_G6"])

    for M in M_VALUES:
        neg_c = neg_res["cells"][M]
        g6_c = g6_res["cells"][M]
        s01089_per_t = S01089_REF["single_solve_steps"] * S01089_REF["per_target_over_single"][M]
        s01089_total = s01089_per_t * M
        s01089_model = 2.0 * math.sqrt(M * S01089_REF["N_G6"])
        cross[M] = {
            "neg_per_target": neg_c["mean_per_target_steps"],
            "g6_matched_per_target": g6_c["mean_per_target_steps"],
            "s01089_g6_per_target": round(s01089_per_t, 2),
            "neg_over_g6_matched": round(neg_c["mean_per_target_steps"] / g6_c["mean_per_target_steps"], 4),
            "neg_over_s01089_g6": round(neg_c["mean_per_target_steps"] / s01089_per_t, 4),
            "pred_sqrt_N_ratio_matched": round(sqrt_n_ratio, 4),
            "pred_sqrt_N_ratio_s01089": round(sqrt_n_ratio_s01089, 4),
            "neg_ratio_to_2sqrtMN": neg_c["mean_ratio_to_2sqrtMN"],
            "g6_matched_ratio_to_2sqrtMN": g6_c["mean_ratio_to_2sqrtMN"],
            "s01089_ratio_to_2sqrtMN": round(s01089_total / s01089_model, 4),
            "norm_ratio_neg_over_g6_matched": round(
                neg_c["mean_ratio_to_2sqrtMN"] / g6_c["mean_ratio_to_2sqrtMN"], 4
            ),
        }

    elapsed = time.perf_counter() - t0
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_rss_mb = ru / (1024.0 * 1024.0) if sys.platform == "darwin" else ru / 1024.0

    all_verified = (
        neg_res["total_verified"] == neg_res["total_targets"]
        and g6_res["total_verified"] == g6_res["total_targets"]
    )
    assert all_verified

    summary = {
        "ok": True,
        "seed": SEED,
        "L_branches": L_BRANCHES,
        "trials_per_cell": TRIALS,
        "M_values": list(M_VALUES),
        "elapsed_s": round(elapsed, 3),
        "curve_build_s": round(t_curves, 3),
        "peak_rss_mb": round(peak_rss_mb, 2),
        "all_verified": all_verified,
        "total_solves_verified": neg_res["total_verified"] + g6_res["total_verified"],
        "sqrt3": round(sqrt3, 4),
        "N_ratio_neg_over_g6_matched": round(n_ratio, 4),
        "negation_campaign": neg_res,
        "g6_matched_campaign": g6_res,
        "s01089_reference": S01089_REF,
        "cross_family_comparison": cross,
    }
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

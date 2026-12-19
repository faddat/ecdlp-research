#!/usr/bin/env python3
"""
T-1732: merge-preserving vs trapping-free escape rules on the negation-map
Pollard rho walk, on certified prime-order j=0 curves (r ~ 2^28).

Class-only lookahead escape (ours): commit the first jump index whose
candidate class does not return to the current class within two default
steps - a function of the class alone, hence merge-preserving; it removes
1-/2-/default-3-cycles, but length-4 DP-free cycles of the composite map
remain (measured), so trapping falls like ~1/J^2 instead of reaching zero.

Arms (paired on identical instances: same curve, secrets, jump tables):
  plain      : no escape (traps in negation 2-cycles)
  lookahead  : class-only candidate-edge escape (ours, merge-preserving)
  random     : history-based random alternate index (NOT merge-preserving)
  idxp1      : history-based index+1 escape (known family)

Every solve is verified by sol == n_secret and [sol]P == Q.
Usage: python3 t1732_escape.py [cells like "64,8;256,8"] [n_inst]
"""
import json
import math
import random
import sys
import time

# ---------------- curve engine (j=0 curves, negation map) ----------------

def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def tonelli(n, p):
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
        i, tmp = 0, t
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
    return r


def ec_add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p)
        Q = ec_add(Q, Q, p)
        k >>= 1
    return R


def cornacchia_3(p):
    r0 = tonelli(-3, p)
    if r0 is None:
        return None
    x0 = r0 if r0 % 2 == 1 else p - r0
    a, b = 2 * p, x0
    lim = math.isqrt(4 * p)
    while b > lim:
        a, b = b, a % b
    rem = 4 * p - b * b
    if rem % 3 != 0:
        return None
    v = math.isqrt(rem // 3)
    return (b, v) if v * v == rem // 3 else None


def find_curve(target_bits):
    """One certified prime-order j=0 curve with r near 2^target_bits."""
    tgt = 1 << target_bits
    p = tgt - (tgt % 6) + 1
    while True:
        p += 6
        if not is_prime(p):
            continue
        cv = cornacchia_3(p)
        if not cv:
            continue
        t, v = cv
        cands = [p + 1 - t, p + 1 + t]
        for s1 in (-1, 1):
            for s2 in (-1, 1):
                if (t + s2 * 3 * v) % 2 == 0:
                    cands.append(p + 1 + s1 * (t + s2 * 3 * v) // 2)
        porders = [r for r in set(cands)
                   if is_prime(r) and abs(r - (p + 1)) < 2 * math.isqrt(p)
                   and r != p and r % 3 == 1]
        if not porders:
            continue
        beta = next(pow(g, (p - 1) // 3, p) for g in range(2, 200)
                    if pow(g, (p - 1) // 3, p) != 1)
        for b in range(1, 40):
            if (27 * b * b) % p == 0:
                continue
            for x in range(1, 200):
                y = tonelli(x * x * x + b, p)
                if y is not None and y != 0:
                    P = (x, y)
                    break
            else:
                continue
            for r in porders:
                if ec_mul(r, P, p) is None and 2 * r > p + 1 + 2 * math.isqrt(p) + 2:
                    phiP = ((beta * P[0]) % p, P[1])
                    for g in range(2, 200):
                        cand = pow(g, (r - 1) // 3, r)
                        if cand != 1:
                            for lam in (cand, (cand * cand) % r):
                                if ec_mul(lam, P, p) == phiP:
                                    assert (beta * beta + beta + 1) % p == 0
                                    return {"p": p, "b": b, "r": r, "P": P}
        # continue scanning p


# ---------------- walk machinery ----------------

def mix64(z):
    z = (z * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return (z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF


def run_solve(curve, n_secret, *, J, DB, arm, seed, detect_mult=40):
    """
    One solver run. Arms:
      plain     - canonical rep step, no escape
      lookahead - class-only candidate-edge escape (ours)
      random    - if candidate class seen in last 8 classes, random alt index
      idxp1     - if candidate class seen in last 8 classes, idx+1
    No trail cap: a trail is 'trapped' if it exceeds detect_mult * 2^DB
    additions without producing a distinct DP (detection bound, not a cap:
    the lookahead arm is expected to never exceed it).
    Returns metrics dict. Verifies the solve before returning.
    """
    p, r, P0 = curve["p"], curve["r"], curve["P"]
    Q0 = ec_mul(n_secret, P0, p)
    rng = random.Random(seed)
    theta = 1.0 / (1 << DB)
    dp_mask = (1 << DB) - 1

    rng_e = random.Random(seed ^ 0x5EED)   # escape/start rng (arm-specific)
    Mpts, Mab = [], []
    for _ in range(J):
        u = rng.randrange(1, r)
        v = rng.randrange(1, r)
        Mpts.append(ec_add(ec_mul(u, P0, p), ec_mul(v, Q0, p), p))
        Mab.append((u, v))

    def idx_of(X):
        return mix64((X[0] << 32) ^ X[1]) % J

    def rep(X):
        # canonical class representative: min y; returns (point, flipped)
        if X[1] <= p - X[1]:
            return (X[0], X[1]), False
        return (X[0], p - X[1]), True

    dp_table = {}
    total_adds = 0          # group additions counted
    segments = []           # additions between consecutive distinct DPs
    since_dp = 0
    trapped = False
    solved = False
    steps = 0

    a = rng_e.randrange(1, r)
    b = rng_e.randrange(1, r)
    X0raw = ec_add(ec_mul(a, P0, p), ec_mul(b, Q0, p), p)
    X, flipped = rep(X0raw)
    if flipped:
        a = (-a) % r
        b = (-b) % r
    recent = []             # last 8 classes (for random/idxp1 arms)
    trail_adds = 0

    while True:
        steps += 1
        j = idx_of(X)
        if arm == "lookahead":
            # class-only candidate-edge test (depth 2): skip any index whose
            # candidate is the same class, or steps back to this class within
            # two default steps (kills 1-, 2- and 3-cycles through X).
            for tries in range(J):
                raw = ec_add(X, Mpts[j], p)
                total_adds += 1
                trail_adds += 1
                if raw is None:
                    j = (j + 1) % J
                    continue
                cand, _ = rep(raw)
                if cand == X:
                    j = (j + 1) % J
                    continue
                j1 = idx_of(cand)
                raw1 = ec_add(cand, Mpts[j1], p)
                total_adds += 1
                trail_adds += 1
                if raw1 is None:
                    j = (j + 1) % J
                    continue
                back1, _ = rep(raw1)
                if back1 == X:
                    j = (j + 1) % J
                    continue
                j2 = idx_of(back1)
                raw2 = ec_add(back1, Mpts[j2], p)
                total_adds += 1
                trail_adds += 1
                if raw2 is None:
                    j = (j + 1) % J
                    continue
                back2, _ = rep(raw2)
                if back2 == X:
                    j = (j + 1) % J
                    continue
                break
        elif arm == "random":
            if X in recent:
                j = rng_e.randrange(J)
        elif arm == "idxp1":
            if X in recent:
                j = (idx_of(X) + 1) % J
        # plain: nothing

        Y = ec_add(X, Mpts[j], p)
        total_adds += 1
        trail_adds += 1
        u, v = Mab[j]
        a = (a + u) % r
        b = (b + v) % r
        if Y is None:
            # point at infinity: perturb deterministically (rare)
            Y = ec_add(X, Mpts[(j + 1) % J], p)
            total_adds += 1
            trail_adds += 1
            u, v = Mab[(j + 1) % J]
            a = (a + u) % r
            b = (b + v) % r
        X, flipped = rep(Y)
        if flipped:
            a = (-a) % r
            b = (-b) % r

        if arm in ("random", "idxp1"):
            recent.append(X)
            if len(recent) > 8:
                recent.pop(0)

        since_dp += 1
        if (mix64((X[0] << 32) ^ X[1]) & dp_mask) == 0:
            # distinguished point
            if X in dp_table:
                a0, b0 = dp_table[X]
                db_ = (b - b0) % r
                if db_ != 0:
                    sol = ((a0 - a) * pow(db_, -1, r)) % r
                    assert sol == n_secret and ec_mul(sol, P0, p) == Q0
                    solved = True
                    segments.append(since_dp)
                    break
                # degenerate collision: keep walking (DP stored); not a trap
            else:
                dp_table[X] = (a, b)
                segments.append(since_dp)
                since_dp = 0
        if since_dp > detect_mult * (1 << DB):
            trapped = True
            break
        if total_adds > 60 * (1 << ((curve["r"].bit_length()) // 2)) and not segments:
            trapped = True
            break

    return {
        "solved": solved, "trapped": trapped,
        "adds": total_adds, "steps": steps,
        "n_dps": len(dp_table) + 1,
        "mean_seg": (sum(segments) / len(segments)) if segments else None,
        "max_seg": max(segments) if segments else None,
        "adds_per_sqrt_r": total_adds / math.sqrt(r),
    }


def main():
    t0 = time.time()
    args = sys.argv[1:]
    cells = [(64, 8), (256, 8), (1024, 8), (1024, 10)]
    n_inst = 200
    arms = ["lookahead", "plain", "random", "idxp1"]
    if args:
        cells = [tuple(int(x) for x in a.split(",")) for a in args[0].split(";")]
        if len(args) > 1:
            n_inst = int(args[1])
        if len(args) > 2:
            arms = args[2].split(",")
    else:
        # default: fast deterministic verification config
        cells = [(256, 8), (1024, 8)]
        n_inst = 40
        arms = ["lookahead", "plain", "idxp1"]

    curve = find_curve(28)
    print(f"curve: p={curve['p']} b={curve['b']} r={curve['r']} "
          f"bits={curve['r'].bit_length()}")

    rng = random.Random(20261219)
    insts = []
    for _ in range(n_inst):
        n_sec = rng.randrange(2, curve["r"] - 1)
        wseed = rng.randrange(1, 1 << 31)
        insts.append((n_sec, wseed))

    out = {"curve": {"p": curve["p"], "b": curve["b"], "r": curve["r"]},
           "cells": {}}
    for (J, DB) in cells:
        cell = {}
        for arm in arms:
            solves = 0
            traps = 0
            adds_list = []
            seg_means = []
            seg_maxes = []
            for (n_sec, wseed) in insts:
                res = run_solve(curve, n_sec, J=J, DB=DB, arm=arm, seed=wseed)
                if res["solved"]:
                    solves += 1
                if res["trapped"]:
                    traps += 1
                adds_list.append(res["adds_per_sqrt_r"])
                if res["mean_seg"] is not None:
                    seg_means.append(res["mean_seg"])
                    seg_maxes.append(res["max_seg"])
            cell[arm] = {
                "solves": solves,
                "traps": traps,
                "mean_adds_per_sqrt_r": round(sum(adds_list) / len(adds_list), 3),
                "mean_seg_over_2DB": round((sum(seg_means) / len(seg_means)) / (1 << DB), 3) if seg_means else None,
                "median_max_seg": sorted(seg_maxes)[len(seg_maxes) // 2] if seg_maxes else None,
            }
            print(f"  (J={J},DB={DB}) {arm:9s}: solves={solves}/{n_inst} "
                  f"traps={traps} adds/sqrt(r)={cell[arm]['mean_adds_per_sqrt_r']:.2f} "
                  f"mean_seg/2^DB={cell[arm]['mean_seg_over_2DB']}")
        out["cells"][f"J{J}_DB{DB}"] = cell

    # lookahead per-step cost: extra additions per committed step
    # (recorded implicitly via adds vs steps; recompute one instance detail)
    out["total_elapsed_s"] = round(time.time() - t0, 1)

    keys = list(out["cells"].keys())
    no_traps = all(out["cells"][c]["lookahead"]["traps"] == 0 for c in keys)
    all_solved = all(out["cells"][c]["lookahead"]["solves"] == n_inst for c in keys)
    compact = {
        "ok": bool(no_traps and all_solved),
        "cell_keys": keys,
        "lookahead_solves_per_cell": [out["cells"][c]["lookahead"]["solves"] for c in keys],
        "lookahead_traps_per_cell": [out["cells"][c]["lookahead"]["traps"] for c in keys],
        "lookahead_adds_per_sqrt_r": [out["cells"][c]["lookahead"]["mean_adds_per_sqrt_r"] for c in keys],
        "lookahead_mean_seg_over_2DB": [out["cells"][c]["lookahead"]["mean_seg_over_2DB"] for c in keys],
        "plain_traps_per_cell": [out["cells"][c]["plain"]["traps"] if "plain" in out["cells"][c] else None for c in keys],
        "plain_solves_per_cell": [out["cells"][c]["plain"]["solves"] if "plain" in out["cells"][c] else None for c in keys],
        "random_traps_per_cell": [out["cells"][c]["random"]["traps"] if "random" in out["cells"][c] else None for c in keys],
        "random_solves_per_cell": [out["cells"][c]["random"]["solves"] if "random" in out["cells"][c] else None for c in keys],
        "random_adds_per_sqrt_r": [out["cells"][c]["random"]["mean_adds_per_sqrt_r"] if "random" in out["cells"][c] else None for c in keys],
        "idxp1_traps_per_cell": [out["cells"][c]["idxp1"]["traps"] if "idxp1" in out["cells"][c] else None for c in keys],
        "n_inst": n_inst,
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(compact))


def hash_arm(arm):
    h = 0
    for ch in arm:
        h = (h * 131 + ord(ch)) & 0xFFFFFFFF
    return h


if __name__ == "__main__":
    main()

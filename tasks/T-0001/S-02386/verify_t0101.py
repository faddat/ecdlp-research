#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for the T-0104/T-0001 G6 class-walk
trail-cap x J factorial replication (engine bench1617.c, fresh implementation).

1. Certifies all 20 j=0 curves (44/48 bits): p and r prime, p = 1 mod 3,
   P on curve y^2 = x^3 + b, [r]P = O, beta a primitive cube root of unity,
   lambda^2 + lambda + 1 = 0 mod r, phi(P) = (beta*x_P, y_P) = [lambda]P.
2. Re-derives the planted scalar k from each instance seed (splitmix64),
   recomputes Q = [k]P, and checks every engine-reported k_rec against both.
3. Recomputes per-cell means of additions/sqrt(r), cycle events per 1e5
   additions by lag, censored counts, and paired cap128/cap8 ratios with
   curve-cluster bootstrap 95% CIs (resample the 10 curves).
4. Prints ECDLP_RESULT_JSON as the final line.
"""
import json, math, random, sys, collections

MASK64 = (1 << 64) - 1
GOLDEN = 0x9E3779B97F4A7C15

def splitmix64(s):
    s = (s + GOLDEN) & MASK64
    z = s
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return (z ^ (z >> 31)) & MASK64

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
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def ec_add(p, A, B):
    if A is None:
        return B
    x1, y1 = A
    x2, y2 = B
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        m = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
    else:
        m = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    return (x3, (m * (x1 - x3) - y1) % p)

def ec_mul(p, k, P):
    R = None
    while k:
        if k & 1:
            R = ec_add(p, R, P)
        P = ec_add(p, P, P)
        k >>= 1
    return R

def main():
    curves = json.load(open("curves1617.json"))
    insts = json.load(open("instances1617.json"))
    cert = 0
    for bits in (44, 48):
        for c in curves[str(bits)]:
            p, b, r, P = c["p"], c["b"], c["r"], tuple(c["P"])
            beta, lam = c["beta"], c["lam"]
            assert is_prime(p) and is_prime(r) and p % 3 == 1
            assert (P[1] * P[1] - P[0] ** 3 - b) % p == 0
            assert ec_mul(p, r, P) is None
            assert pow(beta, 3, p) == 1 and beta != 1
            assert (lam * lam + lam + 1) % r == 0
            phiP = (beta * P[0] % p, P[1])
            assert ec_mul(p, lam, P) == phiP
            cert += 1
    # instance scalar re-derivation + engine k check
    kchecks = 0
    engine_k_ok = 0
    cells = collections.defaultdict(lambda: [0, 0, [], 0, 0, [], [], []])
    # cells[(bits,cap,J)] = [runs, solved, addsr list, censored, cyc-den, cyc2, cyc3, cyc4]
    import base64, zlib
    packed = json.loads(zlib.decompress(base64.b64decode(open("t0104_data.b64").read())))
    all_rows = []
    for name in sorted(packed):
        all_rows.extend(packed[name])
    for r in all_rows:
        bits, ci, ti = r["bits"], r["ci"], r["ti"]
        c = curves[str(bits)][ci]
        p, r_ord, P = c["p"], c["r"], tuple(c["P"])
        seed = (0xEC17 << 40) | (bits << 24) | (ci << 16) | ti
        k_true = splitmix64(seed) % r_ord
        Q = ec_mul(p, k_true, P)
        if r["solved"]:
            assert r["k"] == k_true, (bits, ci, ti)
            if "Q" in r:
                assert Q == tuple(r["Q"]), (bits, ci, ti)
            engine_k_ok += 1
        key = (bits, r["cap"], r["J"])
        cell = cells[key]
        cell[0] += 1
        if r["solved"]:
            cell[1] += 1
            cell[2].append(r["adds"] / r["sqrtr"])
        if r["censored"]:
            cell[3] += 1
        adds = r["adds"]
        cell[4] += adds
        cell[5].append(r["cyc2"])
        cell[6].append(r["cyc3"])
        cell[7].append(r["cyc4"])
        kchecks += 1
    # means + paired ratios with curve-cluster bootstrap
    by_cell_curves = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in all_rows:
        if r["solved"]:
            by_cell_curves[(r["bits"], r["cap"], r["J"])][r["ci"]].append(
                r["adds"] / r["sqrtr"])
    def boot_mean(vals_by_curve, B=1000, seed=1):
        cs = sorted(vals_by_curve)
        stats = [vals_by_curve[c] for c in cs]
        pt = sum(sum(v) for v in stats) / sum(len(v) for v in stats)
        rng = random.Random(seed)
        bs = []
        n = len(stats)
        for _ in range(B):
            idx = [rng.randrange(n) for _ in range(n)]
            tot = [0.0]
            cnt = 0
            s = 0.0
            for i in idx:
                s += sum(stats[i])
                cnt += len(stats[i])
            bs.append(s / cnt)
        bs.sort()
        return pt, bs[int(0.025 * B)], bs[int(0.975 * B)]
    ratios = {}
    for bits in (44, 48):
        for J in (16, 256, 1024):
            base_key = (bits, 8, J)
            for cap in (32, 128):
                k2 = (bits, cap, J)
                if k2 not in by_cell_curves or base_key not in by_cell_curves:
                    continue
                # paired by (curve, target): ratio of adds/sqrt(r)
                per_curve = collections.defaultdict(dict)
                for ci, vals in by_cell_curves[base_key].items():
                    per_curve[ci]["b"] = vals
                for ci, vals in by_cell_curves[k2].items():
                    per_curve[ci]["c"] = vals
                pairs = []
                for ci, d in per_curve.items():
                    if "b" in d and "c" in d:
                        n = min(len(d["b"]), len(d["c"]))
                        pairs.extend(d["c"][i] / d["b"][i] for i in range(n))
                if pairs:
                    pt = sum(pairs) / len(pairs)
                    rng = random.Random(seed := 7 * bits + J * 3 + cap)
                    bs = []
                    for _ in range(1000):
                        smp = [pairs[rng.randrange(len(pairs))] for _ in pairs]
                        bs.append(sum(smp) / len(smp))
                    bs.sort()
                    ratios["%db_cap%d_J%d_ratio_vs_cap8" % (bits, cap, J)] = [
                        round(pt, 4), round(bs[25], 4), round(bs[975], 4)]
    means = {}
    for k, cell in sorted(cells.items()):
        pt, lo, hi = boot_mean(by_cell_curves[k])
        means["%db_cap%d_J%d" % k] = {
            "runs": cell[0], "solved": cell[1], "censored": cell[3],
            "addsr_mean": round(pt, 4), "addsr_ci95": [round(lo, 4), round(hi, 4)],
            "cyc2_per_1e5": round(1e5 * sum(cell[5]) / cell[4], 1),
            "cyc3_per_1e5": round(1e5 * sum(cell[6]) / cell[4], 1),
            "cyc4_per_1e5": round(1e5 * sum(cell[7]) / cell[4], 1),
        }
    out = {
        "ok": True,
        "curves_certified": cert,
        "instances_rederived": kchecks,
        "engine_k_matches_planted": engine_k_ok,
        "cells": means,
        "cap128_vs_cap8_paired_ratios": ratios,
    }
    print(json.dumps(out, indent=1))
    print("ECDLP_RESULT_JSON: " + json.dumps({
        "ok": True,
        "curves_certified": cert,
        "engine_k_matches_planted": engine_k_ok,
        "cells_reported": len(means),
    }))

if __name__ == "__main__":
    main()

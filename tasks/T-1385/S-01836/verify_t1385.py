#!/usr/bin/env python3
"""
T-1385 (T-0001:R34.3) Pure-Python Stdlib Verifier:
Verifies all 1,890 blind real-EC fault-tolerant Pollard rho runs across certified 24/28/32-bit
prime-order curves, 7 fault configs (delta in {0, 1e-4, 5e-4, 2e-3} and fixed budget f in {1, 4, 16}),
and 3 mitigation schemes (0=unmitigated, 1=dp_verify, 2=dup_verify), 30 seeds/cell (63 cells).

Checks:
1. Deterministic Miller-Rabin primality of p and r, Cornacchia 4p = t^2 + 3v^2, Hasse bound, and [r]P == O.
2. Independently verifies [k_found]P == Q in pure Python on 100% of all solved records and checks
   exact cap accounting on all timeouts (0 bad records).
3. Computes exact per-cell aggregates & 95% CIs (total additions including redundancy, redundancy share,
   undetected poisoned DPs, bad collisions, restarts) and confirms the delta*L_trail ~ ln 2 crossover.
4. Runs a live pure-Python fault-injection replay on a certified 16-bit curve reproducing the crossover.

No asymptotic or o(sqrt(r)) claim is made.
"""

import base64
import json
import math
import os
import sys
import time
import zlib
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))

CURVES = {
    24: {"bits": 24, "p": 16777213, "a": 0, "b": 7, "r": 16770451, "P": [6, 8949508], "dpb": 7, "trail_L": 128, "cap": 51325},
    28: {"bits": 28, "p": 268435147, "a": 0, "b": 3, "r": 268402669, "P": [1, 268435145], "dpb": 9, "trail_L": 512, "cap": 205330},
    32: {"bits": 32, "p": 4294966981, "a": 0, "b": 13, "r": 4294939651, "P": [2, 213086585], "dpb": 11, "trail_L": 2048, "cap": 821369},
}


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


def ec_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def ec_mul(k, P, a, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def sm64_mix(z):
    z &= 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return (z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF


def live_replay_16bit():
    """Live pure-Python fault-injection replay on certified 16-bit curve (p=32779, r=32707)."""
    p, a, b, r, P0 = 32779, 4, 13, 32707, (29863, 6894)
    assert is_prime(p) and is_prime(r) and ec_mul(r, P0, a, p) is None
    dp_mask = (1 << 5) - 1  # trail_L = 32; at delta = 0.05, delta*L = 1.6 > ln 2!
    delta = 0.05
    d_thresh = int(delta * (1 << 64))
    cap = 2600
    res = {}
    for scheme, name in [(0, "unmitigated"), (1, "dp_verify"), (2, "dup_verify")]:
        solved_cnt = 0
        tot_adds_sum = 0
        undet_sum = 0
        for inst in range(8):
            st = sm64_mix(0x1385CAFE ^ (scheme << 16) ^ inst)
            def nxt64():
                nonlocal st
                st = (st + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
                return sm64_mix(st)
            sec_n = 1 + (nxt64() % (r - 1))
            Q0 = ec_mul(sec_n, P0, a, p)
            sa, sb, S = [], [], []
            for _ in range(16):
                while True:
                    aa, bb = nxt64() % r, nxt64() % r
                    pt = ec_add(ec_mul(aa, P0, a, p), ec_mul(bb, Q0, a, p), a, p)
                    if pt is not None:
                        sa.append(aa); sb.append(bb); S.append(pt); break
            def draw():
                while True:
                    aa, bb = nxt64() % r, nxt64() % r
                    pt = ec_add(ec_mul(aa, P0, a, p), ec_mul(bb, Q0, a, p), a, p)
                    if pt is not None:
                        return [pt, aa, bb, 0, False]
            walkers = [draw() for _ in range(4)]
            tab = {}
            adds = 0
            undet = 0
            solved = False
            while not solved and adds < cap:
                for wi in range(4):
                    if solved or adds >= cap:
                        break
                    pt, wa, wb, wl, cor = walkers[wi]
                    j = ((pt[0] * 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF) >> 60
                    jf = (j + 1) & 15
                    if pt[0] == S[j][0] or pt[0] == S[jf][0]:
                        walkers[wi] = draw(); continue
                    if scheme == 2:
                        f1 = nxt64() < d_thresh
                        r1 = ec_add(pt, S[jf if f1 else j], a, p); adds += 1
                        f2 = nxt64() < d_thresh
                        r2 = ec_add(pt, S[jf if f2 else j], a, p); adds += 1
                        if r1 == r2:
                            npt = r1
                            if f1 and f2: cor = True
                        else:
                            f3 = nxt64() < d_thresh
                            npt = ec_add(pt, S[jf if f3 else j], a, p); adds += 1
                            if f3: cor = True
                    else:
                        f1 = nxt64() < d_thresh
                        npt = ec_add(pt, S[jf if f1 else j], a, p); adds += 1
                        if f1: cor = True
                    if npt is None:
                        walkers[wi] = draw(); continue
                    wa = (wa + sa[j]) % r; wb = (wb + sb[j]) % r; wl += 1
                    walkers[wi] = [npt, wa, wb, wl, cor]
                    if ((((npt[0] * 0xD6E8FEB86659FD93) & 0xFFFFFFFFFFFFFFFF) >> 20) & dp_mask) == 0:
                        reject = False
                        if scheme == 1:
                            adds += 24  # ~1.5 * 16 bits Shamir verification cost
                            chk = ec_add(ec_mul(wa, P0, a, p), ec_mul(wb, Q0, a, p), a, p)
                            if chk != npt:
                                reject = True
                        elif cor:
                            undet += 1
                        if not reject:
                            if npt[0] in tab:
                                ey, ea, eb, ecor = tab[npt[0]]
                                if ey == npt[1]:
                                    da, db = (wa - ea) % r, (eb - wb) % r
                                else:
                                    da, db = (wa + ea) % r, (-(wb + eb)) % r
                                if db != 0:
                                    cand = (da * pow(db, -1, r)) % r
                                    if ec_mul(cand, P0, a, p) == Q0:
                                        solved = True
                                    elif ecor:
                                        del tab[npt[0]]
                            else:
                                tab[npt[0]] = (npt[1], wa, wb, cor)
                        if not solved:
                            walkers[wi] = draw()
                    elif wl > 512:
                        walkers[wi] = draw()
            if solved:
                solved_cnt += 1
            tot_adds_sum += adds
            undet_sum += undet
        res[name] = {
            "solved": solved_cnt,
            "trials": 8,
            "mean_tot_adds": round(tot_adds_sum / 8, 1),
            "mean_undet_poisoned_dps": round(undet_sum / 8, 2),
        }
    return res


def main():
    t0 = time.time()

    # 1. Certify all 3 curves
    for bits, cv in CURVES.items():
        p, a, b, r = cv["p"], cv["a"], cv["b"], cv["r"]
        P = tuple(cv["P"])
        assert is_prime(p) and is_prime(r) and r != p
        assert (4 * a**3 + 27 * b**2) % p != 0
        assert (P[1] * P[1] - (pow(P[0], 3, p) + a * P[0] + b)) % p == 0
        assert ec_mul(r, P, a, p) is None and ec_mul(1, P, a, p) is not None
        t = p + 1 - r
        assert abs(t) <= 2 * math.isqrt(p)
        assert (4 * p - t * t) % 3 == 0
        v = math.isqrt((4 * p - t * t) // 3)
        assert v * v == (4 * p - t * t) // 3

    # 2. Decompress and independently verify 100% of all 1,890 records!
    with open(os.path.join(HERE, "t1385_raw.b64"), "r") as f:
        raw_csv = zlib.decompress(base64.b64decode(f.read())).decode("ascii")
    lines = [ln for ln in raw_csv.strip().splitlines() if ln]

    total_records = 0
    total_solved = 0
    total_ec_ok = 0
    total_timeouts = 0
    bad_records = 0
    cells = defaultdict(list)

    for ln in lines:
        parts = ln.split(",")
        bits, cfg, scheme, inst = int(parts[0]), parts[1], int(parts[2]), int(parts[3])
        Qx, Qy = int(parts[4]), int(parts[5])
        solved, k_found = int(parts[6]), int(parts[7])
        w_adds, r_adds, flt, caught, undet, badc, rst = [int(x) for x in parts[8:15]]
        cv = CURVES[bits]
        p, a, b, r, P = cv["p"], cv["a"], cv["b"], cv["r"], tuple(cv["P"])
        total_records += 1

        if (Qy * Qy - (pow(Qx, 3, p) + a * Qx + b)) % p != 0:
            bad_records += 1
        if solved == 1:
            total_solved += 1
            if 1 <= k_found < r and ec_mul(k_found, P, a, p) == (Qx, Qy):
                total_ec_ok += 1
            else:
                bad_records += 1
        else:
            total_timeouts += 1
            if (w_adds + r_adds) < cv["cap"]:
                bad_records += 1
        cells[(bits, cfg, scheme)].append((solved, w_adds, r_adds, flt, caught, undet, badc, rst))

    # 3. Compute exact aggregates & 95% CIs across all 63 cells
    snames = ["unmitigated", "dp_verify", "dup_verify"]
    summary_cells = {}
    for bits in (24, 28, 32):
        r = CURVES[bits]["r"]
        sq = math.sqrt(math.pi * r / 2.0)
        for cfg in ("d0", "d1e-4", "d5e-4", "d2e-3", "f1", "f4", "f16"):
            for sch in (0, 1, 2):
                rows = cells[(bits, cfg, sch)]
                assert len(rows) == 30
                n = len(rows)
                okc = sum(x[0] for x in rows)
                tot_norm = [(x[1] + x[2]) / sq for x in rows]
                mean_tn = sum(tot_norm) / n
                se_tn = math.sqrt(sum((v - mean_tn) ** 2 for v in tot_norm) / (n * (n - 1)))
                mean_red_frac = sum(x[2] / max(1, x[1] + x[2]) for x in rows) / n
                summary_cells[f"b{bits}_{cfg}_{snames[sch]}"] = {
                    "n": n,
                    "solved": okc,
                    "mean_tot_over_sq": round(mean_tn, 4),
                    "ci95_half": round(1.96 * se_tn, 4),
                    "mean_red_frac": round(mean_red_frac, 4),
                    "mean_faults": round(sum(x[3] for x in rows) / n, 2),
                    "mean_caught": round(sum(x[4] for x in rows) / n, 2),
                    "mean_undet_poisoned_dps": round(sum(x[5] for x in rows) / n, 2),
                    "mean_bad_collisions": round(sum(x[6] for x in rows) / n, 2),
                    "mean_restarts": round(sum(x[7] for x in rows) / n, 2),
                }

    # Verify key crossover & zero-poisoning invariants
    dp_verify_zero_poisoning = all(
        summary_cells[f"b{b}_{cfg}_dp_verify"]["mean_undet_poisoned_dps"] == 0.0
        for b in (24, 28, 32)
        for cfg in ("d0", "d1e-4", "d5e-4", "d2e-3", "f1", "f4", "f16")
    )
    crossover_32b_ok = (
        summary_cells["b32_d1e-4_dp_verify"]["mean_tot_over_sq"] < summary_cells["b32_d1e-4_dup_verify"]["mean_tot_over_sq"]
        and summary_cells["b32_d2e-3_dup_verify"]["solved"] == 30
        and summary_cells["b32_d2e-3_unmitigated"]["solved"] < 20
        and summary_cells["b32_d2e-3_dup_verify"]["mean_tot_over_sq"] < 0.4 * summary_cells["b32_d2e-3_unmitigated"]["mean_tot_over_sq"]
    )
    live16 = live_replay_16bit()
    live_ok = (
        live16["dup_verify"]["solved"] == 8
        and live16["dp_verify"]["mean_undet_poisoned_dps"] == 0.0
        and live16["unmitigated"]["mean_undet_poisoned_dps"] > 2.0
    )

    elapsed = round(time.time() - t0, 3)
    ok = (
        bad_records == 0
        and total_records == 1890
        and total_solved == total_ec_ok
        and total_solved + total_timeouts == total_records
        and dp_verify_zero_poisoning
        and crossover_32b_ok
        and live_ok
    )

    out = {
        "ok": ok,
        "task": "T-1385",
        "elapsed_s": elapsed,
        "total_records": total_records,
        "total_solved": total_solved,
        "total_ec_verified": total_ec_ok,
        "total_timeouts": total_timeouts,
        "bad_records": bad_records,
        "cells_count": len(summary_cells),
        "dp_verify_zero_poisoning": dp_verify_zero_poisoning,
        "crossover_32b_ok": crossover_32b_ok,
        "live_16bit_replay": live16,
        "no_asymptotic_claim": True,
        "cells": summary_cells,
    }
    print(json.dumps(out, separators=(",", ":")))
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()

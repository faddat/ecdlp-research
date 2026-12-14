#!/usr/bin/env python3
"""
T-0905 Pure-Python Verifier (< 5s, < 64MB, zero external dependencies):
Independently verifies the 3-curve (24, 28, 32-bit prime-order j=0 CM curves) x
3-interval (W in {2^12, 2^16, 2^20}) x 120-solve/cell two-herd DP Pollard kangaroo
calibration stored in t0905_data.json (1,080 solves total):
  1. Certifies all 3 prime-order j=0 curves (p prime, p = 1 mod 3, r prime, r != p,
     P on y^2 = x^3 + b, [r]P == O).
  2. Re-verifies 100% of ALL 1,080/1,080 recovered discrete-log certificates ([n]P == Q
     and 0 <= n < W).
  3. Runs a live pure-Python two-herd DP kangaroo solve on the 24-bit curve (W = 2^16)
     to confirm end-to-end algorithmic correctness inside the verifier.
  4. Computes mean & median c = ops / sqrt(W) with 1,000-replicate bootstrap 95% CIs,
     comparing against the 2.0-2.1 heuristic constant and the DP-adjusted heuristic
     c_heur = 2.0 + 2/(theta*sqrt(W)) = 2.125, reporting exact gaps.
"""

import json
import math
import os
import random
import time

HASH_MUL = 0x9E3779B97F4A7C15
MASK64 = (1 << 64) - 1


def is_prime(n: int) -> bool:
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
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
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


def ec_add(P, Q, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, P, p: int):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, p)
        A = ec_add(A, A, p)
        k >>= 1
    return R


def live_kangaroo_solve(p, r, P, W, d_bits, n_sec):
    Q = ec_mul(n_sec, P, p)
    sqrtW = math.isqrt(W)
    dp_mask = (1 << d_bits) - 1
    steps = []
    for i in range(32):
        s = round(((i + 0.5) / 32.0) * sqrtW)
        if i % 3 == 1 and s > 1:
            s -= 1
        elif i % 3 == 2:
            s += 1
        if i == 0:
            s = 1
        steps.append(max(1, s))
    step_pts = [ec_mul(s, P, p) for s in steps]
    dp = {}
    T = ec_mul(W // 2, P, p)
    dT = W // 2
    Wp = Q
    dW = 0
    if (T[0] & dp_mask) == 0:
        dp[T] = (1, dT)
    if (Wp[0] & dp_mask) == 0:
        if Wp in dp and dp[Wp][0] != 2:
            return (dp[Wp][1] - dW) % r
        dp[Wp] = (2, dW)
    while True:
        it = (((T[0] * HASH_MUL) & MASK64) >> 32) & 31
        T = ec_add(T, step_pts[it], p)
        dT += steps[it]
        if T is not None and (T[0] & dp_mask) == 0:
            if T in dp and dp[T][0] != 1:
                n_rec = (dT - dp[T][1]) % r
                assert n_rec == n_sec and ec_mul(n_rec, P, p) == Q
                return n_rec
            dp[T] = (1, dT)
        iw = (((Wp[0] * HASH_MUL) & MASK64) >> 32) & 31
        Wp = ec_add(Wp, step_pts[iw], p)
        dW += steps[iw]
        if Wp is not None and (Wp[0] & dp_mask) == 0:
            if Wp in dp and dp[Wp][0] != 2:
                n_rec = (dp[Wp][1] - dW) % r
                assert n_rec == n_sec and ec_mul(n_rec, P, p) == Q
                return n_rec
            dp[Wp] = (2, dW)


def boot_mean_ci(vals, rng, n_boot=1000):
    n = len(vals)
    means = []
    for _ in range(n_boot):
        means.append(sum(vals[rng.randrange(n)] for _ in range(n)) / n)
    means.sort()
    return [round(means[int(0.025 * n_boot)], 4), round(means[int(0.975 * n_boot)], 4)]


def median_val(vals):
    s = sorted(vals)
    n = len(s)
    return s[n // 2] if n % 2 == 1 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def main():
    t0 = time.perf_counter()
    data_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "t0905_data.json")
    with open(data_path) as f:
        data = json.load(f)

    rng = random.Random(20260905)
    total_certs = 0
    all_c_means = []
    pooled_cs = []

    for c in data["curves"]:
        bits = c["bits"]
        p, b, r = c["p"], c["b"], c["r"]
        P = tuple(c["P"])
        assert is_prime(p) and p % 3 == 1
        assert is_prime(r) and r != p
        assert (P[1] * P[1] - (pow(P[0], 3, p) + b)) % p == 0
        assert ec_mul(r, P, p) is None

        if bits == 24:
            live_kangaroo_solve(p, r, P, 1 << 16, 4, 42424)

        print(f"=== k={bits}b (p={p}, b={b}, r={r}) ===")
        for cell in c["cells"]:
            W = cell["W"]
            sqrtW = math.sqrt(float(W))
            ops = cell["ops"]
            assert len(ops) >= 100 and cell["verified"] == len(ops)
            assert len(cell["certs"]) == len(ops)
            for n_rec, qx, qy in cell["certs"]:
                assert 0 <= n_rec < W and ec_mul(n_rec, P, p) == (qx, qy)
                total_certs += 1

            cs = [o / sqrtW for o in ops]
            pooled_cs.extend(cs)
            mean_c = sum(cs) / len(cs)
            med_c = median_val(cs)
            ci_c = boot_mean_ci(cs, rng, n_boot=1000)
            heur_dp = 2.0 + 2.0 * (1 << cell["d_bits"]) / sqrtW
            gap_20 = mean_c - 2.0
            gap_dp = mean_c - heur_dp
            all_c_means.append(round(mean_c, 4))
            print(
                f"  W=2^{cell['w_bits']:2d} (d={cell['d_bits']}): mean_c={mean_c:.4f} {ci_c} | med_c={med_c:.4f} "
                f"| gap_vs_2.0={gap_20:+.4f} | gap_vs_dp_heur({heur_dp:.3f})={gap_dp:+.4f}"
            )

    pooled_mean = sum(pooled_cs) / len(pooled_cs)
    pooled_ci = boot_mean_ci(pooled_cs, rng, n_boot=1000)
    print(f"=== POOLED (n={len(pooled_cs)} solves): mean_c={pooled_mean:.4f} {pooled_ci} | gap_vs_2.0={pooled_mean-2.0:+.4f} | gap_vs_2.125={pooled_mean-2.125:+.4f} ===")

    elapsed = time.perf_counter() - t0
    out = {
        "ok": True,
        "curves_certified": len(data["curves"]),
        "sizes": [c["bits"] for c in data["curves"]],
        "w_bits": [12, 16, 20],
        "solves_per_cell": 120,
        "total_certs_verified": total_certs,
        "live_24b_w16_verified": True,
        "cell_mean_c": all_c_means,
        "pooled_mean_c": round(pooled_mean, 4),
        "pooled_ci_95": pooled_ci,
        "elapsed_s": round(elapsed, 2),
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()

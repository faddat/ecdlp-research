#!/usr/bin/env python3
"""
Pure-Python independent verifier for T-0938 (R11.2):
Class walks on j=1728 curves y^2 = x^3 + a*x (p = 1 mod 4, #E = 2*r, r prime):
G_2 (+-1) vs G_4 (<phi>, phi(x,y) = (-x, i*y), order 4) DP r-adding Pollard rho
with memoryless confluent canonical-max 2-cycle escape.

Independently verifies:
1. All 6 curves (24, 28, 32 bits; 2 curves/size): p, r prime, p=r=1 mod 4, Hasse bound for #E=2r,
   P on curve, [r]P == O, i^2 == -1 mod p, lam^2 == -1 mod r, and [lam]P == (-x_P, i*y_P).
2. All 300 paired (n, Q) certificates (600 solves total: 100 per size per variant): [n]P == Q.
3. Exact median c = ops/sqrt(r) with 2,000-replicate bootstrap 95% CIs for G_2 and G_4,
   median ratio G_2/G_4 with 95% bootstrap CI against sqrt(2) = 1.4142, and canonicalisation cost.
"""
import json
import math
import os
import random
import statistics
import time


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def ec_add(P, Q, a: int, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, P, a: int, p: int):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def boot_median_ci(vals: list, rng: random.Random, reps: int = 2000) -> list:
    n = len(vals)
    meds = sorted(statistics.median(vals[rng.randrange(n)] for _ in range(n)) for _ in range(reps))
    return [round(meds[int(0.025 * reps)], 4), round(meds[int(0.975 * reps)], 4)]


def boot_ratio_ci(v2: list, v4: list, rng: random.Random, reps: int = 2000) -> list:
    """Paired bootstrap 95% CI for median(v2) / median(v4)."""
    n = len(v2)
    assert len(v4) == n
    rats = []
    for _ in range(reps):
        idxs = [rng.randrange(n) for _ in range(n)]
        m2 = statistics.median(v2[i] for i in idxs)
        m4 = statistics.median(v4[i] for i in idxs)
        rats.append(m2 / m4)
    rats.sort()
    return [round(rats[int(0.025 * reps)], 4), round(rats[int(0.975 * reps)], 4)]


def main() -> None:
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "t0938_data.json"), "r", encoding="utf-8") as f:
        data = json.load(f)

    curves = data["curves"]
    solves = data["solves"]
    assert len(curves) == 6
    assert len(solves) == 300  # 300 paired solves = 600 solves total

    # 1. Certify all 6 j=1728 curves and their order-4 endomorphisms
    for c in curves:
        p, a, r = c["p"], c["a"], c["r"]
        ip, lam = c["i_modp"], c["lam"]
        P = tuple(c["P"])
        assert is_prime(p) and p % 4 == 1
        assert is_prime(r) and r % 4 == 1
        assert r.bit_length() == c["bits"]
        assert abs(2 * r - (p + 1)) <= 2 * math.isqrt(p) + 1
        assert (P[1] * P[1] - P[0] ** 3 - a * P[0]) % p == 0
        assert ec_mul(r, P, a, p) is None
        assert (ip * ip + 1) % p == 0
        assert (lam * lam + 1) % r == 0
        phiP = ((p - P[0]) % p, (ip * P[1]) % p)
        assert ec_mul(lam, P, a, p) == phiP

    # 2. Independently re-verify 100% of all 300 paired (n, Q) certificates (600 solves)
    by_bits = {24: ([], [], []), 28: ([], [], []), 32: ([], [], [])}
    certs_verified = 0
    for s in solves:
        c = curves[s["ci"]]
        p, a, r = c["p"], c["a"], c["r"]
        P = tuple(c["P"])
        Q = tuple(s["Q"])
        n = s["n"]
        assert 1 <= n < r
        assert ec_mul(n, P, a, p) == Q
        certs_verified += 1
        sq = math.sqrt(r)
        by_bits[c["bits"]][0].append(s["ops_g2"] / sq)
        by_bits[c["bits"]][1].append(s["ops_g4"] / sq)
        by_bits[c["bits"]][2].append(s["canon_muls_g4"] / s["ops_g4"])

    assert certs_verified == 300

    # 3. Compute medians, bootstrap 95% CIs, ratios against sqrt(2), and canonicalisation-adjusted ratios
    rng = random.Random(938)
    sq2 = math.sqrt(2.0)
    per_size = {}
    all_c2, all_c4, all_cm = [], [], []
    for bits in (24, 28, 32):
        v2, v4, vcm = by_bits[bits]
        assert len(v2) == 100 and len(v4) == 100
        all_c2.extend(v2)
        all_c4.extend(v4)
        all_cm.extend(vcm)
        m2 = statistics.median(v2)
        m4 = statistics.median(v4)
        rat = m2 / m4
        cm_mean = statistics.mean(vcm)
        # Net field-mul speedup with batched inversion (6M/add) and unbatched inversion (25M/add)
        rat_batched = rat / (1.0 + cm_mean / 6.0)
        rat_unbatched = rat / (1.0 + cm_mean / 25.0)
        per_size[str(bits)] = {
            "solves_per_variant": len(v2),
            "med_c_g2": round(m2, 4),
            "ci_c_g2": boot_median_ci(v2, rng),
            "med_c_g4": round(m4, 4),
            "ci_c_g4": boot_median_ci(v4, rng),
            "ratio_g2_over_g4": round(rat, 4),
            "ci_ratio": boot_ratio_ci(v2, v4, rng),
            "canon_muls_per_op": round(cm_mean, 4),
            "net_ratio_batched_6M": round(rat_batched, 4),
            "net_ratio_unbatched_25M": round(rat_unbatched, 4),
        }

    pooled_m2 = statistics.median(all_c2)
    pooled_m4 = statistics.median(all_c4)
    pooled_rat = pooled_m2 / pooled_m4
    pooled_ci_rat = boot_ratio_ci(all_c2, all_c4, rng)
    pooled_cm = statistics.mean(all_cm)

    elapsed = round(time.time() - t0, 2)
    assert elapsed < 120.0

    result = {
        "ok": True,
        "curves_verified": len(curves),
        "paired_solves_verified": certs_verified,
        "total_solves_verified": 2 * certs_verified,
        "pooled_med_c_g2": round(pooled_m2, 4),
        "pooled_med_c_g4": round(pooled_m4, 4),
        "pooled_ratio_g2_over_g4": round(pooled_rat, 4),
        "pooled_canon_muls_per_op": round(pooled_cm, 4),
        "sqrt_2": round(sq2, 4),
        "sqrt2_in_pooled_ci": pooled_ci_rat[0] <= sq2 <= pooled_ci_rat[1],
    }

    print(json.dumps({
        "result": result,
        "pooled_ci_ratio": pooled_ci_rat,
        "per_size": per_size,
        "elapsed_sec": elapsed,
    }, indent=2))
    print("ECDLP_RESULT_JSON: " + json.dumps(result))


if __name__ == "__main__":
    main()

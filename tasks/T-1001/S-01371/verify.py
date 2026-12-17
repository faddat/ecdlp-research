#!/usr/bin/env python3
"""
Pure-Python stdlib verifier for T-1001 (R14 Maurer-Wolf 1/3).
Re-certifies all 4 base curves (including P^+(r-1), P^+(r+1) > r^0.4),
re-certifies all 4 cyclic smooth-order auxiliary curves E_aux / F_r,
verifies [n_rec]P == (Qx, Qy) on all 200 stored solves and recomputes all
summary statistics + 95% bootstrap CIs, and executes 12 fresh end-to-end
black-box O_CDH Maurer-Wolf solves (3 per curve) with full invariant checks.
"""
import json
import math
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from maurer_wolf import ECCDHOracle, ec_mul, is_prime, maurer_wolf_solve


def prod_factors(facs):
    out = 1
    for q, e in facs:
        assert is_prime(q) and e >= 1
        out *= q ** e
    return out


def main():
    t0 = time.time()
    with open(os.path.join(HERE, "curves.json")) as f:
        curves = json.load(f)
    with open(os.path.join(HERE, "results.json")) as f:
        res = json.load(f)

    assert len(curves) >= 4
    # 1. Re-certify base curves and cyclic smooth auxiliary curves
    for ci, c in enumerate(curves):
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], tuple(c["P"])
        assert 24 <= c["bits"] <= 40 and p.bit_length() == c["bits"]
        assert is_prime(p) and is_prime(r)
        assert a % p != 0 and b % p != 0
        assert (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p != 0
        assert (P[1] * P[1] - (pow(P[0], 3, p) + a * P[0] + b)) % p == 0
        assert ec_mul(r, P, a, p) is None
        assert abs(r - (p + 1)) <= 2 * math.isqrt(p) and r > 4 * math.isqrt(p)

        # Certify exact factorizations of r-1 and r+1 and non-smoothness > r^0.4
        assert prod_factors(c["r_minus_1_factors"]) == r - 1
        assert prod_factors(c["r_plus_1_factors"]) == r + 1
        pmax_m = max(q for q, _ in c["r_minus_1_factors"])
        pmax_p = max(q for q, _ in c["r_plus_1_factors"])
        assert pmax_m == c["pmax_r_minus_1"] and pmax_m > r ** 0.4
        assert pmax_p == c["pmax_r_plus_1"] and pmax_p > r ** 0.4

        # Certify cyclic smooth-order auxiliary curve E_aux / F_r
        aux = c["aux"]
        A, B, N, G = aux["A"], aux["B"], aux["N"], tuple(aux["G"])
        assert (4 * pow(A, 3, r) + 27 * pow(B, 2, r)) % r != 0
        assert (G[1] * G[1] - (pow(G[0], 3, r) + A * G[0] + B)) % r == 0
        assert prod_factors(aux["factors"]) == N
        assert max(q for q, _ in aux["factors"]) == aux["B_max"]
        # Exact order N and cyclicity via Hasse uniqueness:
        # [N]G == O, [N/q]G != O for all prime q|N, and 2*N > r + 1 + 2*sqrt(r)
        hi = r + 1 + 2 * math.isqrt(r)
        lo = r + 1 - 2 * math.isqrt(r)
        assert lo <= N <= hi and 2 * N > hi
        assert ec_mul(N, G, A, r) is None
        for q, _ in aux["factors"]:
            assert ec_mul(N // q, G, A, r) is not None

    # 2. Verify all 200 stored records (non-tautological [n_rec]P == (Qx, Qy))
    records = res["records"]
    assert len(records) >= 200
    by_ci = {i: [] for i in range(len(curves))}
    for rec in records:
        ci = rec["ci"]
        c = curves[ci]
        P = tuple(c["P"])
        Q_stored = (rec["Qx"], rec["Qy"])
        assert 1 <= rec["n_rec"] < c["r"]
        assert rec["n_rec"] == rec["n"]
        assert ec_mul(rec["n_rec"], P, c["a"], c["p"]) == Q_stored
        assert rec["total_cdh"] == rec["cdh_embed"] + rec["cdh_aux_ops"] + rec["cdh_bsgs"]
        by_ci[ci].append(rec)

    assert all(len(v) >= 50 for v in by_ci.values())

    # 3. Recompute summary statistics + 95% bootstrap CIs
    rng_boot = random.Random(2026)
    boot_cis = {}
    for s_row in res["summary"]:
        ci = s_row["ci"]
        recs = by_ci[ci]
        tot_mean = sum(x["total_cdh"] for x in recs) / len(recs)
        emb_mean = sum(x["cdh_embed"] for x in recs) / len(recs)
        aux_mean = sum(x["cdh_aux_ops"] for x in recs) / len(recs)
        bsgs_mean = sum(x["cdh_bsgs"] for x in recs) / len(recs)
        assert abs(round(tot_mean, 1) - s_row["mean_cdh_total"]) < 1e-6
        assert abs(round(emb_mean, 1) - s_row["mean_cdh_embed"]) < 1e-6
        assert abs(round(aux_mean, 1) - s_row["mean_cdh_aux_ops"]) < 1e-6
        assert abs(round(bsgs_mean, 1) - s_row["mean_cdh_bsgs"]) < 1e-6
        vals = [x["total_cdh"] for x in recs]
        bs = sorted(sum(vals[rng_boot.randrange(len(vals))] for _ in range(len(vals))) / len(vals) for _ in range(1000))
        boot_cis[ci] = [round(bs[25], 1), round(bs[975], 1)]

    # 4. Fresh end-to-end O_CDH Maurer-Wolf solves (3 per curve = 12 total, with full invariant checks)
    rng_fresh = random.Random(99991)
    fresh_ok = 0
    for ci, c in enumerate(curves):
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], tuple(c["P"])
        baby_cache = {}
        for _ in range(3):
            n_secret = rng_fresh.randrange(1, r)
            O = ECCDHOracle(p, a, b, r, P, n_secret, check_invariant=True)
            n_rec, _ = maurer_wolf_solve(O, c["aux"], baby_cache=baby_cache)
            assert n_rec == n_secret and ec_mul(n_rec, P, a, p) == O.Q
            fresh_ok += 1

    elapsed = round(time.time() - t0, 2)
    assert elapsed < 60.0
    out = {
        "ok": True,
        "curves_certified": len(curves),
        "stored_solves_verified": len(records),
        "fresh_solves_verified": fresh_ok,
        "boot_ci_cdh_total": boot_cis,
        "elapsed_s": elapsed,
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()

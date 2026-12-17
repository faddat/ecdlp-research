#!/usr/bin/env python3
"""
Pure-Python stdlib verifier for T-1010 (R15.3 Maurer-Wolf degree accounting).
Re-certifies all 4 base curves and cyclic smooth auxiliary curves, checks
[n_rec]P == (Qx, Qy) and R15.1 inequality d_max*C(t+1,2) >= r-1 on all 100
stored Maurer-Wolf solves and 80 stored degree-1 BSGS control solves, and
re-runs fresh instances of both Maurer-Wolf (12 solves, with invariant checks)
and the degree-1 BSGS control (7 solves across all 4 curves, 24-40 bits).
"""
import json
import math
import os
import random
import resource
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from degree_audit import (
    DegreeInstrumentedOracle,
    bsgs_degree1_solve,
    build_bsgs_baby_table,
    ec_mul,
    is_prime,
    maurer_wolf_solve_instrumented,
)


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
    for c in curves:
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], tuple(c["P"])
        assert 24 <= c["bits"] <= 40 and p.bit_length() == c["bits"]
        assert is_prime(p) and is_prime(r)
        assert a % p != 0 and b % p != 0
        assert (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p != 0
        assert (P[1] * P[1] - (pow(P[0], 3, p) + a * P[0] + b)) % p == 0
        assert ec_mul(r, P, a, p) is None
        assert abs(r - (p + 1)) <= 2 * math.isqrt(p) and r > 4 * math.isqrt(p)
        assert prod_factors(c["r_minus_1_factors"]) == r - 1
        assert prod_factors(c["r_plus_1_factors"]) == r + 1
        assert max(q for q, _ in c["r_minus_1_factors"]) > r ** 0.4
        assert max(q for q, _ in c["r_plus_1_factors"]) > r ** 0.4

        aux = c["aux"]
        A, B, N, G = aux["A"], aux["B"], aux["N"], tuple(aux["G"])
        assert (4 * pow(A, 3, r) + 27 * pow(B, 2, r)) % r != 0
        assert (G[1] * G[1] - (pow(G[0], 3, r) + A * G[0] + B)) % r == 0
        assert prod_factors(aux["factors"]) == N
        hi = r + 1 + 2 * math.isqrt(r)
        lo = r + 1 - 2 * math.isqrt(r)
        assert lo <= N <= hi and 2 * N > hi
        assert ec_mul(N, G, A, r) is None
        for q, _ in aux["factors"]:
            assert ec_mul(N // q, G, A, r) is not None

    # 2. Verify all stored MW records and R15.1 inequality
    mw_recs = res["mw_records"]
    assert len(mw_recs) >= 80
    by_ci_mw = {i: [] for i in range(len(curves))}
    for rec in mw_recs:
        ci = rec["ci"]
        c = curves[ci]
        P = tuple(c["P"])
        assert 1 <= rec["n_rec"] < c["r"] and rec["n_rec"] == rec["n"]
        assert ec_mul(rec["n_rec"], P, c["a"], c["p"]) == (rec["Qx"], rec["Qy"])
        assert rec["total_cdh"] == rec["cdh_embed"] + rec["cdh_aux_ops"] + rec["cdh_bsgs"]
        assert rec["r15_formal_holds"] and rec["r15_eff_holds"]
        ct2 = rec["t_cmp"] * (rec["t_cmp"] + 1) // 2
        assert rec["d_eff"] * ct2 >= c["r"] - 1
        assert rec["d_embed"] * ct2 >= c["r"] - 1
        assert rec["first_gt_1024"]["phase"] == "embed"
        assert rec["first_ge_r"]["phase"] == "embed"
        by_ci_mw[ci].append(rec)
    assert all(len(v) >= 20 for v in by_ci_mw.values())

    # Recompute MW summary means and minimum slacks
    for row in res["mw_summary"]:
        recs = by_ci_mw[row["ci"]]
        assert abs(round(sum(x["total_cdh"] for x in recs) / len(recs), 1) - row["mean_cdh_total"]) < 1e-6
        assert abs(round(sum(x["t_cmp"] for x in recs) / len(recs), 1) - row["mean_t_cmp"]) < 1e-6
        assert min(x["r15_eff_slack"] for x in recs) == row["min_r15_eff_slack"]
        assert min(x["r15_formal_log10_slack"] for x in recs) == row["min_r15_formal_log10_slack"]

    # 3. Verify all stored degree-1 BSGS control records
    ctrl_recs = res["ctrl_records"]
    by_ci_ctrl = {i: [] for i in range(len(curves))}
    for rec in ctrl_recs:
        ci = rec["ci"]
        c = curves[ci]
        P = tuple(c["P"])
        assert rec["d_max"] == 1 and rec["cdh_calls"] == 0
        assert 1 <= rec["n_rec"] < c["r"] and rec["n_rec"] == rec["n"]
        assert ec_mul(rec["n_rec"], P, c["a"], c["p"]) == (rec["Qx"], rec["Qy"])
        assert rec["t_worst"] * (rec["t_worst"] + 1) // 2 >= c["r"] - 1
        by_ci_ctrl[ci].append(rec)
    assert all(len(v) >= 20 for v in by_ci_ctrl.values())

    # 4. Run fresh Maurer-Wolf solves (3 per curve = 12 total, with full invariant checks)
    rng = random.Random(77777)
    fresh_mw = 0
    for ci, c in enumerate(curves):
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], tuple(c["P"])
        baby_cache = {}
        for _ in range(3):
            n_secret = rng.randrange(1, r)
            O = DegreeInstrumentedOracle(p, a, b, r, P, n_secret, check_invariant=True)
            n_rec, diag = maurer_wolf_solve_instrumented(O, c["aux"], baby_cache=baby_cache)
            assert n_rec == n_secret and ec_mul(n_rec, P, a, p) == (O.Q[0], O.Q[1])
            assert diag["r15_formal_holds"] and diag["r15_eff_holds"]
            assert diag["first_gt_1024"]["phase"] == "embed"
            fresh_mw += 1

    # 5. Run fresh degree-1 BSGS control solves across all 4 curves (2 on 24/30/36b, 1 on 40b)
    fresh_ctrl = 0
    for ci, c in enumerate(curves):
        p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], tuple(c["P"])
        table, m, baby_ops = build_bsgs_baby_table(P, a, p, r)
        n_run = 2 if c["bits"] <= 36 else 1
        for _ in range(n_run):
            n_secret = rng.randrange(1, r)
            Q = ec_mul(n_secret, P, a, p)
            n_rec, cdiag = bsgs_degree1_solve(Q, P, a, p, r, table, m, baby_ops)
            assert n_rec == n_secret and ec_mul(n_rec, P, a, p) == Q
            assert cdiag["d_max"] == 1 and cdiag["cdh_calls"] == 0
            fresh_ctrl += 1
        del table

    elapsed = round(time.time() - t0, 2)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports ru_maxrss in bytes, Linux reports KiB
    rss_mb = round(rss / (1024 * 1024) if sys.platform == "darwin" else rss / 1024, 1)
    assert elapsed < 120.0
    assert rss_mb < 512.0

    out = {
        "ok": True,
        "curves_certified": len(curves),
        "stored_mw_verified": len(mw_recs),
        "stored_ctrl_verified": len(ctrl_recs),
        "fresh_mw_verified": fresh_mw,
        "fresh_ctrl_verified": fresh_ctrl,
        "peak_rss_mb": rss_mb,
        "elapsed_s": elapsed,
    }
    print("ECDLP_RESULT_JSON: " + json.dumps(out))


if __name__ == "__main__":
    main()

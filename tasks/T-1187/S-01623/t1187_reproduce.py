#!/usr/bin/env python3
"""Replay verifier for T-1187 (label-reading Floyd rho experiment).

Re-runs every stored trial from t1187_results.json using pure stdlib Python and
checks the exact operation counts, the scaling summary, the exhaustive small-r
replay, and the concrete elliptic-curve validation on platform instance I-001.
The final stdout line is ECDLP_RESULT_JSON: {...}.
"""
import json, math, os, random, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path: sys.path.insert(0, HERE)
import t1187_experiment as E

def main():
    t0 = time.time()
    D = json.load(open(os.path.join(HERE, "t1187_results.json")))
    S = D["summary"]

    # --- replay every scaling trial ---
    for bits in E.SIZE_BITS:
        s = D["sizes"][str(bits)]
        assert s["r"] == E.prev_prime(2 ** bits)
        assert s["trials"] == E.TRIAL_COUNTS[bits] == len(s["Ts"])
        assert s["budget"] == math.ceil(E.BUDGET_FACTOR * math.sqrt(s["r"]))
        assert s["cap"] == math.ceil(E.CAP_FACTOR * math.sqrt(s["r"]))
        for i in range(s["trials"]):
            r, n, salt, jumps, a0, b0 = E.trial_params(bits, i)
            ok, ops, att = E.floyd_with_restarts(r, n, jumps, salt, a0, b0, s["cap"],
                                                 118800000 + bits * 1000 + i)
            assert ok and ops == s["Ts"][i], (bits, i, ok, ops, s["Ts"][i])
        assert s["sum_T"] == sum(s["Ts"])
        assert s["solved"] == s["trials"]
        assert s["successes_within_budget"] == sum(x <= s["budget"] for x in s["Ts"])
        assert abs(s["mean_T"] - s["sum_T"] / s["trials"]) < 1e-9
        assert abs(s["bound_live"] - (4 * s["budget"] + 2) / s["r"]) < 1e-15
        assert abs(s["bound_all"] - (20 * s["budget"] + 2) / s["r"]) < 1e-15
        assert s["success_fraction_budget"] > s["bound_live"]
        assert s["success_fraction_budget"] > s["bound_all"]

    # --- replay exhaustive toy secrets ---
    for rstr, t in D["toy_exhaustive"].items():
        r = int(rstr)
        assert t["trials"] == r == len(t["Ts"])
        rng = random.Random(777000 + r)
        jumps = E.jump_table(rng, r); salt = rng.randrange(1, 1 << 60)
        a0 = rng.randrange(r); b0 = rng.randrange(r)
        assert t["budget"] == math.ceil(E.BUDGET_FACTOR * math.sqrt(r))
        for n in range(r):
            ok, ops, att = E.floyd_with_restarts(r, n, jumps, salt, a0, b0,
                                                 math.ceil(E.CAP_FACTOR * math.sqrt(r)),
                                                 777500000 + r * 1000 + n)
            assert ok and ops == t["Ts"][n], (r, n, ops, t["Ts"][n])
        assert t["solved"] == r
        assert t["successes_within_budget"] == sum(x <= t["budget"] for x in t["Ts"])
        assert abs(t["mean_T_over_sqrt_r"] - t["mean_T"] / math.sqrt(r)) < 1e-9

    # --- concrete EC replay on I-001 ---
    I = E.I001; p, a, b, r = I["p"], I["a"], I["b"], I["r"]; P, Q = I["P"], I["Q"]
    assert E.is_prime(p) and E.is_prime(r)
    assert (P[1] * P[1] - (P[0] ** 3 + a * P[0] + b)) % p == 0
    assert (Q[1] * Q[1] - (Q[0] ** 3 + a * Q[0] + b)) % p == 0
    assert E.ec_mul(r, P, a, p) is None
    c = D["ec_validation"]["checks"]
    assert c["I001_secret"] == D["ec_validation"]["I001_secret"] == 10421855
    assert E.ec_mul(c["I001_secret"], P, a, p) == Q
    good = 0
    for j in range(20):
        rng = random.Random(9200 + j)
        d = rng.randrange(1, r)
        Qd = E.ec_mul(d, P, a, p)
        jumps = E.jump_table(rng, r); salt = rng.randrange(1, 1 << 60)
        a0 = rng.randrange(r); b0 = rng.randrange(r)
        nh2, ops2, deg2 = E.ec_floyd_rho(p, a, b, r, P, Qd, d, jumps, salt, a0, b0,
                                          100 * math.isqrt(r))
        assert nh2 == d and E.ec_mul(nh2, P, a, p) == Qd
        good += 1
    assert good == D["ec_validation"]["random_solved"] == 20

    out = dict(S)
    out["under_120s"] = (time.time() - t0) < 120.0
    print("ECDLP_RESULT_JSON: " + json.dumps(out, sort_keys=True))
    print("replay_seconds=%.1f" % (time.time() - t0), file=sys.stderr)

if __name__ == "__main__":
    main()

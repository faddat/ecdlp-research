#!/usr/bin/env python3
"""Stdlib-only verifier/analysis for T-1212: re-verifies every recovered scalar [k]P == Q in pure Python and summarises
E[T]/sqrt(r) per (size, policy) with bootstrap CIs, tail quantiles, false-candidate counts and the Las Vegas bound checks."""
import json, math, random

def add(A, B, a, p):
    if A is None: return B
    if B is None: return A
    if A[0] == B[0]:
        if (A[1] + B[1]) % p == 0: return None
        l = (3 * A[0] * A[0] + a) * pow(2 * A[1], -1, p) % p
    else: l = (B[1] - A[1]) * pow(B[0] - A[0], -1, p) % p
    x = (l * l - A[0] - B[0]) % p
    return (x, (l * (A[0] - x) - A[1]) % p)

def mul(n, X, a, p):
    R = None
    while n:
        if n & 1: R = add(R, X, a, p)
        X = add(X, X, a, p); n >>= 1
    return R

def q(v, f):
    s = sorted(v); return s[min(len(s) - 1, int(f * len(s)))]

LB = (2 / 3) * math.sqrt(2)   # Las Vegas bound on E[T]/sqrt(r): int_0^sqrt(2r) (1 - t^2/(2r)) dt = (2/3) sqrt(2r)

def main():
    res = json.load(open("results.json"))
    rng = random.Random(1)
    ok = True; nfalse = 0; out = {}
    for bits in sorted({x["bits"] for x in res}):
        rs = [x for x in res if x["bits"] == bits]
        for pol in rs[0]["runs"]:
            t = []
            for x in rs:
                p, a, P, Qp = x["p"], x["a"], tuple(x["P"]), tuple(x["Q"])
                d = x["runs"][pol]
                ok &= mul(int(d["k"]), P, a, p) == Qp
                nfalse += d["false_cand"]
                t.append(d["steps"] / math.sqrt(x["r"]))
            n = len(t)
            mean = sum(t) / n
            bs = sorted(sum(t[rng.randrange(n)] for _ in range(n)) / n for _ in range(1000))
            F = lambda xv: sum(1 for v in t if v <= xv) / n
            viol = max(F(xv) - (xv * xv / 2 + 1 / math.sqrt(1)) * 0 - xv * xv / 2 for xv in (0.25, 0.5, 0.75, 1.0, 1.25))
            out[(bits, pol)] = {"n": n, "mean": round(mean, 3), "ci": [round(bs[25], 3), round(bs[974], 3)], "median": round(q(t, .5), 3),
                                "p90": round(q(t, .9), 3), "p99": round(q(t, .99), 3), "frac_below_LB": round(F(LB), 3),
                                "max_cdf_excess_over_x2/2": round(viol, 3),
                                "restarts": round(sum(x["runs"][pol]["restarts"] for x in rs) / n, 2),
                                "false_cand": sum(x["runs"][pol]["false_cand"] for x in rs),
                                "trivial": sum(x["runs"][pol]["trivial"] for x in rs)}
    for (b, pol), v in out.items(): print(b, pol, v)
    print("false candidates in total", nfalse, "all verified", ok)
    ok &= all(v["n"] >= 30 for v in out.values())
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok)}))

if __name__ == "__main__":
    main()

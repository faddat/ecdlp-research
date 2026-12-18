#!/usr/bin/env python3
"""Stdlib-only verifier/analysis: re-verifies every saved solution [k]P == Q in pure Python and recomputes
quantiles, bootstrap CIs and the KS statistic against the Rayleigh law P(T > t sqrt r) = exp(-t^2/2)."""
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

def ks(v):
    s = sorted(v); n = len(s); d = 0.0
    for i, t in enumerate(s):
        F = 1 - math.exp(-t * t / 2)
        d = max(d, abs(F - i / n), abs(F - (i + 1) / n))
    lam = (math.sqrt(n) + 0.12 + 0.11 / math.sqrt(n)) * d
    pv = 2 * sum((-1) ** (k - 1) * math.exp(-2 * k * k * lam * lam) for k in range(1, 101))
    return d, min(1.0, max(0.0, pv))

def main():
    res = json.load(open("results.json"))
    ok_all = True; out = {}
    rng = random.Random(1)
    for bits in sorted({x["bits"] for x in res}):
        rs = [x for x in res if x["bits"] == bits]
        for x in rs:
            p, a = x["p"], x["a"]
            P, Q = tuple(x["P"]), tuple(x["Q"])
            on = lambda Z: (Z[1] ** 2 - (Z[0] ** 3 + a * Z[0] + x["b"])) % p == 0
            ok_all &= on(P) and on(Q) and mul(x["r"], P, a, p) is None and mul(x["k"], P, a, p) == Q
        t = [x["steps"] / math.sqrt(x["r"]) for x in rs]
        n = len(t)
        mean = sum(t) / n
        def stats(v): return [sum(v) / len(v), q(v, .5), q(v, .9), q(v, .99)]
        base = stats(t); bs = [stats([t[rng.randrange(n)] for _ in range(n)]) for _ in range(1000)]
        ci = [(sorted(c[i] for c in bs)[25], sorted(c[i] for c in bs)[974]) for i in range(4)]
        d, pv = ks(t)
        sigma = math.sqrt(sum(v * v for v in t) / (2 * n))
        dpb = rs[0]["dp_bits"]; W = rs[0]["walkers"]
        shift = (W + 1) * 2 ** dpb / math.sqrt(sum(x["r"] for x in rs) / n)
        d2, pv2 = ks([max(v - shift, 1e-9) for v in t])
        out[bits] = {"n": n, "mean": round(base[0], 4), "median": round(base[1], 4), "p90": round(base[2], 4), "p99": round(base[3], 4),
                     "ci": [[round(a_, 3), round(b_, 3)] for a_, b_ in ci], "ks_D": round(d, 4), "ks_p": round(pv, 4),
                     "sigma_hat": round(sigma, 4), "dp_bits": dpb, "overhead_shift": round(shift, 4), "ks_D_shifted": round(d2, 4), "ks_p_shifted": round(pv2, 4),
                     "mean_dps": round(sum(x["dps"] for x in rs) / n, 1), "mean_trails": round(sum(x["trails"] for x in rs) / n, 1),
                     "frac_above_2.385": round(sum(1 for v in t if v >= 2.385) / n, 4)}
    for b, v in out.items(): print(b, v)
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok_all and all(v["n"] >= 200 for v in out.values()))}))

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Stdlib-only verifier/analysis for T-1221: re-verifies every recovered k on the j=0 curve (a=0) and summarises
additions, ns/step, seconds and the plain/class speedups with bootstrap intervals."""
import json, math, random

def add(A, B, p):
    if A is None: return B
    if B is None: return A
    if A[0] == B[0]:
        if (A[1] + B[1]) % p == 0: return None
        l = 3 * A[0] * A[0] * pow(2 * A[1], -1, p) % p
    else: l = (B[1] - A[1]) * pow(B[0] - A[0], -1, p) % p
    x = (l * l - A[0] - B[0]) % p
    return (x, (l * (A[0] - x) - A[1]) % p)

def mul(n, X, p):
    R = None
    while n:
        if n & 1: R = add(R, X, p)
        X = add(X, X, p); n >>= 1
    return R

def main():
    res = json.load(open("results.json"))
    rng = random.Random(1)
    ok = True; out = {}
    for bits in sorted({x["bits"] for x in res}):
        rs = [x for x in res if x["bits"] == bits]
        for x in rs:
            p = x["p"]; P, Q = tuple(x["P"]), tuple(x["Q"])
            on = lambda Z: (Z[1] ** 2 - Z[0] ** 3 - x["b"]) % p == 0
            ok &= on(P) and on(Q) and mul(x["r"], P, p) is None and pow(x["beta"], 3, p) == 1 and x["beta"] != 1
            ok &= pow(x["lam"], 3, x["r"]) == 1 and x["lam"] != 1
            for v in x["runs"].values(): ok &= mul(int(v["k"]), P, p) == Q
        n = len(rs)
        sq = [math.sqrt(x["r"]) for x in rs]
        def col(name, key): return [x["runs"][name][key] for x in rs]
        def mean(v): return sum(v) / len(v)
        def ci(f, reps=1000):
            idx = [[rng.randrange(n) for _ in range(n)] for _ in range(reps)]
            vals = sorted(f(i) for i in idx); return [round(vals[25], 3), round(vals[974], 3)]
        row = {"n": n}
        for name in ("plain", "class"):
            st = col(name, "steps"); sec = col(name, "seconds"); nsps = col(name, "ns_per_step")
            row[name] = {"steps_over_sqrt_r": round(mean([s / q_ for s, q_ in zip(st, sq)]), 3),
                         "ci": ci(lambda i: mean([st[j] / sq[j] for j in i])),
                         "ns_per_step": round(mean(nsps), 1), "sec_per_solve": round(mean(sec), 3),
                         "escapes_per_1e3_steps": round(1000 * sum(col(name, "escapes")) / sum(st), 2)}
        pst, cst = col("plain", "steps"), col("class", "steps")
        psec, csec = col("plain", "seconds"), col("class", "seconds")
        row["speedup_additions"] = round(sum(pst) / sum(cst), 3)
        row["speedup_additions_ci"] = ci(lambda i: sum(pst[j] for j in i) / sum(cst[j] for j in i))
        row["speedup_wall"] = round(sum(psec) / sum(csec), 3)
        row["speedup_wall_ci"] = ci(lambda i: sum(psec[j] for j in i) / sum(csec[j] for j in i))
        out[bits] = row
    for b, v in out.items(): print(b, v)
    ok &= all(v["n"] >= 100 for v in out.values())
    print("ideal sqrt(6) =", round(math.sqrt(6), 3))
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok)}))

if __name__ == "__main__":
    main()

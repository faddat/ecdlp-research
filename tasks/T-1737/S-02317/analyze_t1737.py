"""Deterministic stdlib verifier/analyser for T-1737 (structured small-scalar jump tables vs random jump tables)."""
import base64, zlib, json, math, random, collections
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1]+Q[1]) % p == 0: return None
        l = (3*P[0]*P[0]+a)*pow(2*P[1], -1, p) % p
    else: l = (Q[1]-P[1])*pow(Q[0]-P[0], -1, p) % p
    x = (l*l-P[0]-Q[0]) % p; return (x, (l*(P[0]-x)-P[1]) % p)
def mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add(R, P, a, p)
        P = add(P, P, a, p); k >>= 1
    return R
ARMS = {0: "random", 1: "uniform[1,2^12]", 2: "geometric(mean 64)", 3: "uniform[1,2^16]", 4: "uniform[1,2^24]"}
def cboot(f, cl, B, seed):
    rng = random.Random(seed); m = len(cl); v = []
    for _ in range(B):
        ix = [rng.randrange(m) for _ in range(m)]
        v.append(f(ix))
    v.sort(); return v[int(0.025*B)], v[int(0.975*B)]
def main():
    rows = [list(map(int, l.split())) for l in zlib.decompress(base64.b64decode(open("data.b64").read())).decode().split("\n")]
    curves = {}; nver = 0
    cells = collections.defaultdict(dict)   # (bits, J, arm) -> idx -> record
    for t in rows:
        idx, p, a, r, b, px, py, qx, qy, nj, arm, db, adds, gen, capc, dps, usel, badk, rep, found = t
        key = (p, a, b)
        if key not in curves:
            assert is_prime(p) and is_prime(r) and (4*a**3+27*b*b) % p != 0 and r > 4*math.isqrt(p)+4
            assert (py*py-px**3-a*px-b) % p == 0 and mul(r, (px, py), a, p) is None
            curves[key] = len(curves)
        assert (qy*qy-qx**3-a*qx-b) % p == 0
        ok = found >= 0
        if ok:
            assert mul(found, (px, py), a, p) == (qx, qy); nver += 1
        bits = r.bit_length() if False else {24: 24, 28: 28, 32: 32}[idx//1000]
        cells[(bits, 1 << nj, arm)][idx] = (curves[key], r, adds, gen, capc, dps, usel, badk, rep, ok)
    out = {"ok": True, "rows": len(rows), "curves": len(curves), "solved": sum(1 for t in rows if t[-1] >= 0), "verified": nver, "cells": {}, "verdict": {}}
    for key in sorted(cells):
        R = cells[key]; ids = sorted(R); n = len(ids)
        base = [math.sqrt(math.pi*R[i][1]/2) for i in ids]
        ratio = [R[i][2]/base[j] for j, i in enumerate(ids)]
        cl = collections.defaultdict(list)
        for j, i in enumerate(ids): cl[R[i][0]].append(j)
        cl = list(cl.values())
        mean = sum(ratio)/n
        lo, hi = cboot(lambda ix: sum(ratio[j] for c in ix for j in cl[c])/sum(len(cl[c]) for c in ix), cl, 600, hash((key[0], key[1], key[2])) & 0xffff)
        sol = [ratio[j] for j, i in enumerate(ids) if R[i][9]]
        srt = sorted(ratio)
        out["cells"]["%d|%d|%d" % key] = {"n": n, "solved": len(sol), "censored": n-len(sol), "mean": round(mean, 3), "ci": [round(lo, 3), round(hi, 3)],
            "median": round(srt[n//2], 3), "mean_solved": round(sum(sol)/max(1, len(sol)), 3),
            "gen_adds": round(sum(R[i][3] for i in ids)/n, 1), "gen_over_sqrt": round(sum(R[i][3]/base[j] for j, i in enumerate(ids))/n, 4),
            "dps": round(sum(R[i][5] for i in ids)/n, 1), "cap_per_run": round(sum(R[i][4] for i in ids)/n, 3),
            "useless_per_run": round(sum(R[i][6] for i in ids)/n, 3), "badk_per_run": round(sum(R[i][7] for i in ids)/n, 3), "repeat_per_run": round(sum(R[i][8] for i in ids)/n, 3)}
    # paired comparison with the random arm at the same (bits, J): ratio of means, cluster bootstrap
    for (bits, J, arm) in sorted(cells):
        if arm == 0: continue
        A = cells[(bits, J, arm)]; Rn = cells[(bits, J, 0)]
        ids = sorted(set(A) & set(Rn)); cl = collections.defaultdict(list)
        for j, i in enumerate(ids): cl[A[i][0]].append(j)
        cl = list(cl.values())
        a = [A[i][2] for i in ids]; r0 = [Rn[i][2] for i in ids]
        f = lambda ix: sum(a[j] for c in ix for j in cl[c])/sum(r0[j] for c in ix for j in cl[c])
        pt = sum(a)/sum(r0); lo, hi = cboot(f, cl, 600, 7*bits+J+arm)
        v = "accept" if (lo >= 0.9 and hi <= 1.1) else ("refute" if (lo > 1.1 or hi < 0.9) else "inconclusive")
        out["verdict"]["%d|%d|%d" % (bits, J, arm)] = {"ratio_to_random": round(pt, 3), "ci": [round(lo, 3), round(hi, 3)], "verdict_10pct": v}
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))
main()

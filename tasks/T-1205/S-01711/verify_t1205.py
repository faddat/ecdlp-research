#!/usr/bin/env python3
"""Pure-stdlib verifier for T-1205 (R25.3): interval kangaroo calibration on a certified prime-order curve.
1. certifies the curve (prime p, prime r >= 2^44, r = |E| by Hasse, [r]P = O),
2. regenerates every secret n from the recorded seed (splitmix64) and checks found == n and [found]P == Q for every solve,
3. recomputes all statistics (mean / median ops per sqrt(W), 95% bootstrap CI, DP memory, useless collisions, failures),
4. runs a live independent 24-bit kangaroo (all three variants) in pure Python.
Usage: python3 verify_t1205.py [results.json]   (prints one ECDLP_RESULT_JSON line; no timings so output is deterministic)"""
import json, sys, math

M64 = (1 << 64) - 1

def is_prime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

class SM:  # splitmix64, identical to the C engine's rnd()
    def __init__(self, st): self.s = st & M64
    def next(self):
        self.s = (self.s + 0x9E3779B97F4A7C15) & M64
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
        return z ^ (z >> 31)

class EC:
    def __init__(s, p, a, b): s.p, s.a, s.b = p, a, b
    def add(s, P, Q):
        if P is None: return Q
        if Q is None: return P
        p = s.p; x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0: return None
            l = (3 * x1 * x1 + s.a) * pow(2 * y1, -1, p) % p
        else: l = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (l * l - x1 - x2) % p
        return (x3, (l * (x1 - x3) - y1) % p)
    def neg(s, P): return None if P is None else (P[0], (-P[1]) % s.p)
    def mul(s, k, P):
        if k < 0: return s.neg(s.mul(-k, P))
        R = None
        while k:
            if k & 1: R = s.add(R, P)
            P = s.add(P, P); k >>= 1
        return R

def secret(seed, s, W):
    g = SM((seed * 1000003 + s * 7919 + 17) & M64)
    for _ in range(10): g.next()
    return g.next() % W

def quantile(v, q): return v[min(len(v) - 1, int(q * len(v)))]

def boot_ci(vals, B=1000, seed=12345):
    g = SM(seed); n = len(vals); ms = []
    for _ in range(B):
        t = 0
        for _ in range(n): t += vals[g.next() % n]
        ms.append(t / n)
    ms.sort()
    return quantile(ms, 0.025), quantile(ms, 0.975)

def stats(rows, wl):
    sw = 2 ** (wl // 2)
    ok = [r for r in rows if r["ok"]]
    v = [r["ops"] for r in ok]
    sv = sorted(v); n = len(v)
    med = (sv[n // 2] + sv[(n - 1) // 2]) / 2
    lo, hi = boot_ci(v)
    useless = sum(r["useless"] for r in ok); tot = useless + len(ok)
    return {"n": len(rows), "solved": n, "mean": round(sum(v) / n / sw, 3), "median": round(med / sw, 3),
            "ci95": [round(lo / sw, 3), round(hi / sw, 3)], "p90": round(quantile(sv, 0.9) / sw, 3),
            "dps_mean": round(sum(r["dps"] for r in ok) / n, 1), "dp_bytes_mean": round(32 * sum(r["dps"] for r in ok) / n),
            "useless_frac": round(useless / tot, 3), "tt_ww_per_solve": round((sum(r["tt"] for r in ok) + sum(r["ww"] for r in ok)) / n, 3),
            "restarts_mean": round(sum(r["restarts"] for r in ok) / n, 1), "escapes_mean": round(sum(r["escapes"] for r in ok) / n, 1)}

# ---------------- live independent 24-bit run (pure Python) ----------------
def live(E, P, var, wl, seed):
    p = E.p; W = 1 << wl; Wh = W // 2; sw = 1 << (wl // 2)
    g = SM(seed); n = g.next() % W
    Q = E.mul(n, P); Qp = E.add(Q, E.neg(E.mul(Wh, P)))
    m = max(1, int((0.4 if var == 0 else 0.5 if var == 1 else 2.0) * sw))
    sj = [1 + g.next() % (2 * m) for _ in range(32)]; SJ = [E.mul(x, P) for x in sj]
    dpb = wl // 2 - (8 if var == 2 else 6); mask = (1 << dpb) - 1
    idx = lambda x: ((x * 0x9E3779B97F4A7C15) & M64) >> 59
    isdp = lambda x: (((x * 0xD6E8FEB86659FD93) & M64) >> 20) & mask == 0
    if var == 0: ws = [[E.mul(1, P), 0, 1, 0, 0], [Qp, 1, 0, 1, 0]]
    elif var == 1:
        A = W // 4
        ws = [[E.mul(A, P), 0, A, 0, 0], [E.neg(E.mul(A, P)), 0, -A, 1, 0], [Qp, 1, 0, 2, 1], [E.neg(Qp), -1, 0, 3, 1]]
    else:
        ws = []
        for i in range(32):
            e = g.next() % (W // 2) - W // 4
            R = E.mul(e, P)
            if i & 1: R = E.add(Qp, R); ws.append([R, 1, e, i, 1, []])
            else: ws.append([R, 0, e, i, 0, []])
    tab = {}; ops = 0; limit = 80 * sw; half = (p - 1) // 2
    def finish(a1, b1, a2, b2):
        if a1 == a2: return None
        d, e = a1 - a2, b2 - b1
        if e % d: return None
        nn = e // d + Wh
        if 0 <= nn < W and E.mul(nn, P) == Q: return nn
        return None
    while ops < limit:
        for w in ws:
            R, al, be = w[0], w[1], w[2]
            if var == 2:
                h = w[5]; h.insert(0, (R, al, be))
                del h[8:]
                hit = next((L for L in (2, 4, 6) if len(h) > L and h[L][0] == R), 0)
                if hit:
                    c = min(range(hit), key=lambda q: h[q][0][0]); Rc, al, be = h[c]
                    j = (idx(Rc[0]) + 1) & 31; Rn = E.add(Rc, SJ[j]); be += sj[j]; ops += 1; w[5] = []
                else:
                    j = idx(R[0]); Rn = E.add(R, SJ[j]); be += sj[j]; ops += 1
                if Rn[1] > half: Rn = (Rn[0], p - Rn[1]); al, be = -al, -be
            else:
                j = idx(R[0]); Rn = E.add(R, SJ[j]); be += sj[j]; ops += 1
            w[0], w[1], w[2] = Rn, al, be
            if isdp(Rn[0]):
                key = Rn
                if key in tab:
                    a2, b2, id2 = tab[key]
                    r = finish(a2, b2, al, be)
                    if r is not None: return {"ok": r == n, "ops": ops}
                else: tab[key] = (al, be, w[3])
                if var == 2:  # restart from fresh random start
                    e = g.next() % (W // 2) - W // 4; R2 = E.mul(e, P)
                    if w[4]: R2 = E.add(Qp, R2); w[0], w[1], w[2], w[5] = R2, 1, e, []
                    else: w[0], w[1], w[2], w[5] = R2, 0, e, []
    return {"ok": False, "ops": ops}

def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "results.json"
    D = json.load(open(path))
    c = D["curve"]; p, a, b, r, P = c["p"], c["a"], c["b"], c["r"], tuple(c["P"])
    E = EC(p, a, b)
    hasse = abs(r - (p + 1)) <= 2 * math.isqrt(p) + 1
    cert = {"p_prime": is_prime(p), "r_prime": is_prime(r), "r_bits": r.bit_length(), "hasse": hasse, "r_gt_4sqrtp": r > 4 * math.isqrt(p) + 4,
            "P_on_curve": (P[1] ** 2 - P[0] ** 3 - a * P[0] - b) % p == 0, "rP_is_O": E.mul(r, P) is None, "p_mod4": p % 4}
    cert["certified_prime_order"] = bool(cert["p_prime"] and cert["r_prime"] and hasse and cert["r_gt_4sqrtp"] and cert["P_on_curve"] and cert["rP_is_O"] and r >= 2 ** 44)
    nver = nbad = 0
    cells = {}
    for key, rows in D["main"].items():
        var, wl = int(key.split("-")[0]), int(key.split("-")[1])
        W = 1 << wl; rr = []
        for x in rows:
            row = dict(zip(D["cols"], x)); rr.append(row)
            n = secret(row["seed"], row["s"], W)
            good = (n == row["n"])
            if row["ok"]:
                good = good and row["found"] == n and E.mul(row["found"], P) == E.mul(n, P)
            nver += 1; nbad += (not good)
        cells[key] = stats(rr, wl)
    sens = {}
    for key, rows in D["sens"].items():
        wl = D["cfg"][key]["wl"]; W = 1 << wl; rr = []
        for x in rows:
            row = dict(zip(D["cols"], x)); rr.append(row)
            n = secret(row["seed"], row["s"], W)
            good = (n == row["n"]) and (not row["ok"] or (row["found"] == n and E.mul(row["found"], P) == E.mul(n, P)))
            nver += 1; nbad += (not good)
        s = stats(rr, wl)
        sens[key] = [s["n"], s["solved"], s["mean"], s["ci95"]]
    lv = {}
    for var in (0, 1, 2):
        res = [live(E, P, var, 24, 777 + 31 * i + var) for i in range(3)]
        lv[str(var)] = {"ok": all(x["ok"] for x in res), "ops_over_sqrtW": [round(x["ops"] / 4096, 2) for x in res]}
    out = {"curve": cert, "rows_checked": nver, "rows_bad": nbad, "cells": cells, "sens": sens, "live24": lv,
           "bounds": {"det_shift": 2.0, "sym_shift": round(math.sqrt(2), 3), "neg_orbit": 1.0}, "no_sub_sqrt_claim": True}
    print("ECDLP_RESULT_JSON: " + json.dumps(out, sort_keys=True, separators=(",", ":")))

if __name__ == "__main__":
    main()

"""T-0858 verifier. Inputs: data.json (curves, configs, seed), results.b64 (zlib+base64 of 9-byte records per solve:
uint32 ops, 5-byte n_rec XOR n_true, in job order cell-major). Targets are derived from the seed exactly as in dp.c
(n_true = 1 + splitmix(splitmix(seed ^ 0xABCDEF ^ cell<<24 ^ i)) mod (N-1)), so every recovered log is re-verified by
[n_rec]P == [n_true]P == Q on the curve. Then it recomputes median c = ops/sqrt(N) with order-statistic 95% CIs per cell,
the pre-registered model M0 (Poisson thinning, Teske-Polya alpha_s, 1+theta), two trivial baselines, and error tables."""
import json, math, zlib, base64, os, random
HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "data.json")))
curves, cfgs, seed, SOLVES = D["curves"], D["cfgs"], D["seed"], D["solves"]
raw = zlib.decompress(base64.b64decode(open(os.path.join(HERE, "results.b64")).read()))
M64 = (1 << 64) - 1
def splitmix(x):
    x = (x + 0x9E3779B97F4A7C15) & M64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & M64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & M64
    return x ^ (x >> 31)

def isprime(n):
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
def add(p, a, P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else: l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)
def mul(p, a, k, P):
    R = None
    while k:
        if k & 1: R = add(p, a, R, P)
        P = add(p, a, P, P); k >>= 1
    return R

for c in curves:
    p, a, b, N, P = c["p"], c["a"], c["b"], c["N"], tuple(c["P"])
    assert isprime(p) and isprime(N) and (4 * a ** 3 + 27 * b * b) % p
    assert (P[1] ** 2 - P[0] ** 3 - a * P[0] - b) % p == 0 and mul(p, a, N, P) is None and abs(p + 1 - N) <= 2 * math.isqrt(p) + 2

# job layout (same order as dp.c)
cells = []   # (curve index, cfg index, mode)
for ci, c in enumerate(curves):
    for gi, g in enumerate(cfgs):
        if g["bits"] == c["bits"]:
            for mode in (0, 1): cells.append((ci, gi, mode))
assert len(raw) == 9 * SOLVES * len(cells), (len(raw), SOLVES, len(cells))

def alpha(s): return math.sqrt(s / (s - 1.0) * (1.0 + 1.0 / s ** 2 + 3.5 / s ** 3))
def m0_median(s, T, d, N):
    """M0: F(c) = 1 - exp(-Lambda(c)), Lambda = [c^2/2 - beta c + beta^2 (1 - e^{-c/beta})]/alpha^2; median * (1+theta)."""
    th = 2.0 ** -d; a = alpha(s); b = T / (th * math.sqrt(N))
    def lam(c):
        x = c / b
        br = b * b * (x ** 3 / 6 - x ** 4 / 24 + x ** 5 / 120) if x < 1e-4 else 0.5 * c * c - b * c + b * b * (1 - math.exp(-x))
        return max(br, 0.0) / (a * a)
    lo, hi = 0.0, 8.0
    while 1 - math.exp(-lam(hi)) < 0.5: hi *= 2
    for _ in range(70):
        m = (lo + hi) / 2
        if 1 - math.exp(-lam(m)) < 0.5: lo = m
        else: hi = m
    return (1 + th) * (lo + hi) / 2, b
def median(v): v = sorted(v); m = len(v) // 2; return v[m] if len(v) % 2 else 0.5 * (v[m - 1] + v[m])

bad = 0; unsolved = 0; rows = []
for cell, (ci, gi, mode) in enumerate(cells):
    c, g = curves[ci], cfgs[gi]; N = c["N"]; P = tuple(c["P"]); cs = []
    for i in range(SOLVES):
        o = 9 * (cell * SOLVES + i)
        ops = int.from_bytes(raw[o:o + 4], "little"); delta = int.from_bytes(raw[o + 4:o + 9], "little")
        if delta == (1 << 40) - 1: unsolved += 1; cs.append(ops / math.sqrt(N)); continue   # censored at the cap, kept in the median
        ntrue = 1 + splitmix(splitmix(seed ^ 0xABCDEF ^ (cell << 24) ^ i)) % (N - 1)
        nrec = ntrue ^ delta   # stored as XOR with the target scalar (0 for a correct recovery)
        Q = mul(c["p"], c["a"], ntrue, P)
        if mul(c["p"], c["a"], nrec, P) != Q: bad += 1
        cs.append(ops / math.sqrt(N))
    cs.sort(); n = len(cs); med = median(cs)
    lo, hi = cs[max(0, int(math.floor(0.5 * n - 0.98 * math.sqrt(n))))], cs[min(n - 1, int(math.ceil(0.5 * n + 0.98 * math.sqrt(n))) - 1)]
    pred, beta = m0_median(g["s"], g["T"], g["d"], N)
    al = alpha(g["s"]); th = 2.0 ** -g["d"]
    b1 = 1.4; b2 = (1 + th) * (1.1774 * al + beta)
    rows.append(dict(cell=cell, bits=c["bits"], curve=ci, s=g["s"], T=g["T"], d=g["d"], mode=mode, beta=round(beta, 3), n=n, med=round(med, 4),
                     ci=[round(lo, 3), round(hi, 3)], m0=round(pred, 4), base_const=b1, base_add=round(b2, 4), mean=round(sum(cs) / n, 4)))

def err(r, k): return (r[k] - r["med"]) / r["med"]
def summ(sel, k):
    e = [err(r, k) for r in sel]
    return dict(mean_abs_pct=round(100 * sum(abs(x) for x in e) / len(e), 1), max_abs_pct=round(100 * max(abs(x) for x in e), 1),
                bias_pct=round(100 * sum(e) / len(e), 1), within15=sum(1 for x in e if abs(x) <= 0.15), cells=len(e))
out = {}
for mode in (0, 1):
    for bits in sorted({r["bits"] for r in rows}):
        sel = [r for r in rows if r["mode"] == mode and r["bits"] == bits]
        out[f"mode{mode}/{bits}"] = {k: summ(sel, k) for k in ("m0", "base_const", "base_add")}
tot = {f"mode{mode}": {k: summ([r for r in rows if r["mode"] == mode], k) for k in ("m0", "base_const", "base_add")} for mode in (0, 1)}
# effect of the trail-start mode: ratio of medians random/AP per size (mean over cells), bootstrap-free descriptive
ratio = {}
for bits in sorted({r["bits"] for r in rows}):
    rr = []
    for r0 in [r for r in rows if r["mode"] == 0 and r["bits"] == bits]:
        r1 = next(r for r in rows if r["mode"] == 1 and r["curve"] == r0["curve"] and (r["s"], r["T"], r["d"]) == (r0["s"], r0["T"], r0["d"]))
        rr.append(r1["med"] / r0["med"])
    ratio[bits] = round(sum(rr) / len(rr), 3)
res = dict(cells=len(cells), solves=len(cells) * SOLVES, unsolved=unsolved, bad=bad, by_size=out, totals=tot, random_over_AP_median_ratio=ratio, table=rows)
if os.environ.get("ECDLP_WRITE_SUMMARY"): json.dump(res, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bad == 0, "verified": len(cells) * SOLVES - unsolved - bad, "bad": bad, "unsolved": unsolved,
      "m0_within15": [tot["mode0"]["m0"]["within15"], tot["mode1"]["m0"]["within15"]], "cells_per_mode": len(cells) // 2}))

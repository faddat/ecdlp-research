#!/usr/bin/env python3
"""T-1880: multiplicative-character l1 norm M(p,L) of interval indicators, exact up to FFT rounding (Bluestein, stdlib only)."""
import math, cmath, json, random

def fft(a, inv=False):
    n = len(a); a = a[:]
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit; bit >>= 1
        j ^= bit
        if i < j: a[i], a[j] = a[j], a[i]
    ln = 2
    while ln <= n:
        ang = (2 if inv else -2) * math.pi / ln
        h = ln // 2
        tw = [cmath.exp(1j * ang * t) for t in range(h)]
        for s in range(0, n, ln):
            for t in range(h):
                u = a[s + t]; v = a[s + t + h] * tw[t]
                a[s + t] = u + v; a[s + t + h] = u - v
        ln <<= 1
    if inv:
        a = [x / n for x in a]
    return a

class Blue:
    def __init__(self, n):
        self.n = n
        N = 1
        while N < 2 * n - 1: N <<= 1
        self.N = N
        self.c = [cmath.exp(1j * math.pi * ((j * j) % (2 * n)) / n) for j in range(n)]
        b = [0j] * N
        for m in range(n):
            b[m] = self.c[m].conjugate()
            if m: b[N - m] = self.c[m].conjugate()
        self.B = fft(b)
    def dft(self, f):  # X_k = sum_j f_j exp(+2 pi i k j / n)
        n, N = self.n, self.N
        a = [f[j] * self.c[j] for j in range(n)] + [0j] * (N - n)
        A = fft(a)
        r = fft([x * y for x, y in zip(A, self.B)], inv=True)
        return [self.c[k] * r[k] for k in range(n)]

def factor(m):
    fs = []; d = 2
    while d * d <= m:
        if m % d == 0:
            fs.append(d)
            while m % d == 0: m //= d
        d += 1
    if m > 1: fs.append(m)
    return fs

def prim_root(p):
    fs = factor(p - 1)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in fs): return g

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

def Ls(p):
    return {"half": p // 2, "sqrt": math.isqrt(p), "p34": int(round(p ** 0.75))}

def norms(p, bl, g):
    n = p - 1
    ind = [0] * p; x = 1
    for j in range(n):
        ind[x] = j; x = x * g % p
    out = {}
    for name, L in Ls(p).items():
        f = [0j] * n
        for x in range(1, L + 1): f[ind[x]] = 1 + 0j
        T = bl.dft(f)
        out[name] = (L, sum(abs(T[k]) for k in range(1, n)))
    return out

def naive(p, g, L):
    n = p - 1; ind = {}; x = 1
    for j in range(n): ind[x] = j; x = x * g % p
    return sum(abs(sum(cmath.exp(2j * math.pi * k * ind[x] / n) for x in range(1, L + 1))) for k in range(1, n))

def addnorm(p, L):  # additive control: sum_{k=1}^{p-1} |sum_{x=1}^L e(kx/p)| = sum |sin(pi k L/p)/sin(pi k/p)|
    return sum(abs(math.sin(math.pi * k * L / p) / math.sin(math.pi * k / p)) for k in range(1, p))

def ols(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs); sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx; a = my - b * mx
    res = sum((y - a - b * x) ** 2 for x, y in zip(xs, ys))
    se = math.sqrt(res / (n - 2) / sxx)
    return a, b, se, res

def main():
    P = primes_upto(10000)
    sel = [p for p in P if 7 <= p <= 1000]
    big = [p for p in P if p > 1000]
    random.seed(1880)
    # log-spread large primes
    sel += sorted(random.sample([p for p in big if p <= 3000], 14) + random.sample([p for p in big if 3000 < p <= 10000], 10) + [9973])
    sel = sorted(set(sel))
    sel = [p for p in sel if p <= 600] [::1] + [p for p in sel if p > 600]
    # keep all primes <=300 stride 2 to bound time
    sel = [p for i, p in enumerate(sel) if p > 300 or i % 2 == 0 or p < 60] if False else sel
    sub = [p for p in sel if p <= 300][::2] + [p for p in sel if p > 300]
    sel = sorted(set(sub))
    # exactness check against naive O(n^2) for small p
    maxerr = 0.0
    for p in (7, 11, 13, 31, 61, 101):
        g = prim_root(p); bl = Blue(p - 1); no = norms(p, bl, g)
        for name, (L, M) in no.items():
            maxerr = max(maxerr, abs(M - naive(p, g, L)))
    assert maxerr < 1e-6, maxerr
    rows = []
    for p in sel:
        g = prim_root(p); bl = Blue(p - 1); no = norms(p, bl, g)
        row = {"p": p}
        for name, (L, M) in no.items():
            row[name] = (L, M)
        rows.append(row)
    summ = {}
    rng = random.Random(7)
    for name in ("half", "sqrt", "p34"):
        rat = [(r["p"], r[name][1] / (r["p"] * math.sqrt(r[name][0]))) for r in rows if r["p"] >= 300 and r[name][0] >= 2]
        v = [x for _, x in rat]
        m = sum(v) / len(v); sd = math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1))
        bs = sorted(sum(rng.choice(v) for _ in v) / len(v) for _ in range(2000))
        base = [r[name][1] / ((r["p"] - 2) * math.sqrt(math.pi * r[name][0]) / 2) for r in rows if r["p"] >= 300]
        allr = [r[name][1] / (r["p"] * math.sqrt(r[name][0])) for r in rows]
        out = [r["p"] for r in rows if not (0.45 <= r[name][1] / (r["p"] * math.sqrt(r[name][0])) <= 0.90)]
        # growth fits for p>=100: log M = a + b log p  (b = 1+e), versus M = c p log p (log-resid)
        sub2 = [r for r in rows if r["p"] >= 100]
        xs = [math.log(r["p"]) for r in sub2]; ys = [math.log(r[name][1]) for r in sub2]
        a, b, se, res1 = ols(xs, ys)
        # Theta(p log p): best constant in log space
        cl = sum(y - math.log(r["p"] * math.log(r["p"])) for y, r in zip(ys, sub2)) / len(ys)
        res2 = sum((y - cl - math.log(r["p"] * math.log(r["p"]))) ** 2 for y, r in zip(ys, sub2))
        # Theta(p sqrt L) with fixed constant
        cs = sum(y - math.log(r["p"] * math.sqrt(r[name][0])) for y, r in zip(ys, sub2)) / len(ys)
        res3 = sum((y - cs - math.log(r["p"] * math.sqrt(r[name][0]))) ** 2 for y, r in zip(ys, sub2))
        # drift of the ratio with p: slope of ratio against log p, p>=300
        a2, b2, se2, _ = ols([math.log(p) for p, _ in rat], v)
        summ[name] = {"mean_p300": round(m, 4), "sd": round(sd, 4), "boot95": [round(bs[50], 4), round(bs[1949], 4)],
                      "min_all": round(min(allr), 4), "max_all": round(max(allr), 4), "outside_[0.45,0.90]": len(out),
                      "primes_outside_first": out[:8], "deficit_vs_gauss": round(sum(base) / len(base), 4),
                      "logslope_M_vs_p": round(b, 3), "logslope_se": round(se, 3),
                      "sse_p_sqrtL": round(res3, 4), "sse_p_logp": round(res2, 4), "sse_free": round(res1, 4),
                      "ratio_drift_per_ln_p": round(b2, 4), "ratio_drift_se": round(se2, 4), "n300": len(v)}
    add = {}
    for name in ("half", "sqrt"):
        pr = [r["p"] for r in rows if r["p"] >= 300]
        add[name] = round(sum(addnorm(p, [r for r in rows if r["p"] == p][0][name][0]) / (p * math.log([r for r in rows if r["p"] == p][0][name][0])) for p in pr[:30]) / len(pr[:30]), 3)
    print("primes", len(rows), "p range", rows[0]["p"], rows[-1]["p"], "max |fft-naive|", maxerr)
    for k, v in summ.items(): print(k, json.dumps(v))
    print("additive control A/(p ln L), first 30 primes>=300:", add, "(2/pi=0.637 for L=sqrt p)")
    print(json.dumps({"primes": len(rows), "pmax": rows[-1]["p"],
                      "half": summ["half"]["mean_p300"], "sqrt": summ["sqrt"]["mean_p300"], "p34": summ["p34"]["mean_p300"],
                      "outside_half": summ["half"]["outside_[0.45,0.90]"], "outside_sqrt": summ["sqrt"]["outside_[0.45,0.90]"], "outside_p34": summ["p34"]["outside_[0.45,0.90]"]}))
main()

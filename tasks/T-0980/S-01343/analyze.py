import glob, json, math, random, re, zlib, base64
CFGS = {0: (32, 8), 1: (64, 8), 2: (32, 32)}      # config -> (jump table size s, DP scale s_dp = theta*sqrt(r))
CAP = 150.0
def load_raw(d="out"):
    rows = []
    for f in sorted(glob.glob(d + "/k*_c*_*.txt")):
        cfg, ci, k = map(int, re.match(r".*k(\d+)_c(\d+)_(\d+)\.txt", f).groups())
        for ln in open(f):
            t = ln.split()
            if len(t) != 11: continue
            sv, n, nf, W, E, D, waste, starts, useless, _, st = map(int, t)
            rows.append([cfg, ci, k, sv, n, nf, W, D, starts, st])
    return rows
def alpha2(s): return s / (s - 1) * (1 + s ** -2 + 3.5 * s ** -3)
def F0(c): return 1 - math.exp(-c * c / 2)                       # pure Rayleigh birthday law, sigma = sqrt(r)
def F1(c, s, sdp):                                               # Poisson-thinning model with DP delay (beta = 1/s_dp)
    b = 1.0 / sdp
    lam = (c * c / 2 - b * c + b * b * (1 - math.exp(-c / b))) / alpha2(s)
    return 1 - math.exp(-lam)
def ks(sample_c, n_total, F):
    # sample_c: sorted completed values; censored runs count as +inf (never reach F's range); n_total includes them
    d = 0.0
    for i, c in enumerate(sample_c):
        f = F(c); d = max(d, abs((i + 1) / n_total - f), abs(i / n_total - f))
    return d
def kolm_p(d, n):
    x = (math.sqrt(n) + 0.12 + 0.11 / math.sqrt(n)) * d
    return min(1.0, max(0.0, 2 * sum((-1) ** (k - 1) * math.exp(-2 * k * k * x * x) for k in range(1, 100))))
def quant(v, n_total, p):
    k = math.ceil(p * n_total) - 1
    return v[k] if k < len(v) else float('inf')
def os_ci(v, n_total, p):
    # distribution-free 95% CI [X_(l), X_(u)] for the p-quantile: P(Bin(n,p) <= l-1) <= .025 < P(Bin <= l), P(Bin <= u-1) >= .975
    pm = [math.exp(math.lgamma(n_total + 1) - math.lgamma(i + 1) - math.lgamma(n_total - i + 1) + i * math.log(p) + (n_total - i) * math.log(1 - p)) for i in range(n_total + 1)]
    cum = 0.0; cd = []
    for x in pm: cum += x; cd.append(cum)
    l = 1
    while l < n_total and cd[l] <= 0.025: l += 1     # largest rank l with cd[l-1] <= .025
    u = 1
    while u <= n_total and cd[u - 1] < 0.975: u += 1
    f = lambda rank: v[rank - 1] if 1 <= rank <= len(v) else float('inf')
    return f(l), f(min(u, n_total))
def boot_q(v, n_total, p, B, rng):
    out = []
    for _ in range(B):
        s = sorted((v[rng.randrange(len(v))] if (j := rng.randrange(n_total)) < len(v) else float('inf')) for _ in range(n_total))
        out.append(quant(s, n_total, p))
    out.sort(); return out[int(.025 * B)], out[min(B - 1, int(.975 * B))]
def cells(rows, curves):
    cs = {}
    for r in rows: cs.setdefault((r[0], r[1]), []).append(r)
    return cs
def cell_stats(rs, curve, cfg, B=0, rng=None):
    sq = math.sqrt(curve['r']); s, sdp = CFGS[cfg]; n = len(rs)
    v = sorted(r[6] / sq for r in rs if r[9] == 1)
    out = dict(n=n, ok=len(v), cens=n - len(v))
    out['ks0'] = ks(v, n, F0); out['ks1'] = ks(v, n, lambda c: F1(c, s, sdp))
    out['p0'] = kolm_p(out['ks0'], n); out['p1'] = kolm_p(out['ks1'], n)
    for p in (.5, .9, .99):
        q = quant(v, n, p); lo, hi = os_ci(v, n, p); out['q%g' % p] = q; out['ci%g' % p] = [lo, hi]
        out['m1_%g' % p] = bisect(lambda c: F1(c, s, sdp), p); out['m0_%g' % p] = bisect(F0, p)
        if B: out['bci%g' % p] = list(boot_q(v, n, p, B, rng))
    out['mean'] = sum(v) / len(v); out['ncheck'] = n
    return out
def bisect(F, p):
    lo, hi = 1e-9, 60.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if F(mid) < p: lo = mid
        else: hi = mid
    return (lo + hi) / 2
def pooled(rows, curves, cfg):
    rs = [r for r in rows if r[0] == cfg]; s, sdp = CFGS[cfg]; n = len(rs)
    v = sorted(r[6] / math.sqrt(curves[r[1]]['r']) for r in rs if r[9] == 1)
    d0 = ks(v, n, F0); d1 = ks(v, n, lambda c: F1(c, s, sdp))
    out = dict(n=n, ok=len(v), ks0=d0, ks1=d1, p0=kolm_p(d0, n), p1=kolm_p(d1, n))
    for p in (.5, .9, .99): out['q%g' % p] = quant(v, n, p); out['ci%g' % p] = list(os_ci(v, n, p))
    # empirical success probability within c*sqrt(r), Wilson 95%
    out['succ'] = {}
    for c in (1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0):
        k = sum(1 for x in v if x <= c); ph = k / n; z = 1.96
        den = 1 + z * z / n; ctr = (ph + z * z / (2 * n)) / den; hw = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
        out['succ'][str(c)] = [ph, ctr - hw, ctr + hw, F0(c), F1(c, s, sdp)]
    return out
def analyze(rows, curves, B=0):
    rng = random.Random(3); cs = cells(rows, curves)
    cl = {"%d_%d" % k: cell_stats(v, curves[k[1]], k[0], B, rng) for k, v in sorted(cs.items())}
    pl = {str(cfg): pooled(rows, curves, cfg) for cfg in CFGS}
    return dict(cells=cl, pooled=pl, n_total=len(rows), n_ok=sum(r[9] == 1 for r in rows))
if __name__ == "__main__":
    curves = json.load(open("curves4.json")); rows = load_raw()
    json.dump(dict(rows=rows), open("results.json", "w"))
    open("results.z64", "wb").write(base64.b64encode(zlib.compress(json.dumps(dict(rows=rows)).encode(), 9)))
    a = analyze(rows, curves, B=1000); json.dump(a, open("analysis.json", "w"), indent=1)
    print(a['n_total'], a['n_ok'])
    for k, v in a['pooled'].items(): print(k, {x: v[x] for x in ('n', 'ok', 'ks0', 'p0', 'ks1', 'p1', 'q0.5', 'q0.9', 'q0.99')})

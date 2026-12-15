import json, math, random, glob, os, re, zlib, base64
S_LIST = (0.5, 1, 2, 8); M_LIST = (1, 4, 16, 64, 256)
def load_raw(d="out"):
    rows = []
    for f in sorted(glob.glob(d + "/c*_m*_s*.txt")):
        ci, m, s = re.match(r".*c(\d+)_m(\d+)_s([\d.]+)\.txt", f).groups()
        for ln in open(f):
            t = ln.split()
            if len(t) != 11: continue
            sv, n, nf, W, E, D, waste, starts, useless, _, st = map(int, t)
            rows.append([int(ci), int(m), float(s), sv, n, nf, W, E, D, waste, starts, useless, st])
    return rows
def solve_ls(X, y):
    # 2-parameter least squares y = c1 x1 + c2 x2 (no intercept), normal equations
    a = sum(u[0] * u[0] for u in X); b = sum(u[0] * u[1] for u in X); c = sum(u[1] * u[1] for u in X)
    e = sum(u[0] * v for u, v in zip(X, y)); f = sum(u[1] * v for u, v in zip(X, y))
    det = a * c - b * b
    return ((e * c - f * b) / det, (a * f - b * e) / det)
def cells(rows, curves):
    cs = {}
    for r in rows:
        cs.setdefault((r[0], r[1], r[2]), []).append(r)
    return cs
def feats(curves, ci, m, s):
    r = curves[ci]['r']; return (math.sqrt(r), math.sqrt(m * r) / s)   # sqrt(r), m/theta
def in_regime(m, s, rho_max=1.0):
    return math.sqrt(m) / s <= rho_max and s * math.sqrt(m) >= 4   # delay <= sqrt(r) and trail length <= sqrt(r)/4
RHO_MAX = 1.0   # model regime: delay m/theta <= RHO_MAX * sqrt(r), i.e. sqrt(m)/s <= RHO_MAX
def fit(rows, curves, rho_max=None):
    rho_max = RHO_MAX if rho_max is None else rho_max
    X = []; y = []
    for rw in rows:
        if rw[12] != 1 or not in_regime(rw[1], rw[2], rho_max): continue
        X.append(feats(curves, rw[0], rw[1], rw[2])); y.append(rw[6])
    # relative least squares: weight by 1/sqrt(r) so curves count equally
    Xs = [(u[0] / u[0], u[1] / u[0]) for u in X]; ys = [v / u[0] for u, v in zip(X, y)]
    return solve_ls(Xs, ys)
def boot(rows, curves, B, seed=7):
    rng = random.Random(seed); cs = cells(rows, curves); keys = sorted(cs); out = []
    for _ in range(B):
        rr = []
        for k in keys:
            c = cs[k]; rr += [c[rng.randrange(len(c))] for _ in c]
        out.append(fit(rr, curves))
    def q(v, p): v = sorted(v); return v[min(len(v) - 1, int(p * len(v)))]
    return [(q([o[i] for o in out], .025), q([o[i] for o in out], .975)) for i in (0, 1)]
def table(rows, curves):
    cs = cells(rows, curves); tab = []
    for (ci, m, s), c in sorted(cs.items()):
        ok = [x for x in c if x[12] == 1]; r = curves[ci]['r']; sr = math.sqrt(r)
        if not ok: tab.append(dict(ci=ci, m=m, s=s, n=len(c), ok=0)); continue
        mean = lambda i: sum(x[i] for x in ok) / len(ok)
        Wm = mean(6); pred_f = feats(curves, ci, m, s)
        tab.append(dict(ci=ci, m=m, s=s, n=len(c), ok=len(ok), cens=len(c) - len(ok), W=Wm / sr, E=mean(7) / sr, D=mean(8), D_over_sqrt=mean(8) / sr,
                        waste=mean(9), waste_over_inv_theta=mean(9) / (sr / (s * math.sqrt(m))), starts=mean(10), useless=mean(11), delay=pred_f[1] / sr))
    return tab
def analyze(rows, curves, B=2000):
    c1, c2 = fit(rows, curves); ci = boot(rows, curves, B)
    tab = table(rows, curves)
    # model residual per cell: (mean W - model)/model, pooled over curves by (m,s)
    res = {}
    for t in tab:
        if not t['ok']: continue
        mod = c1 + c2 * t['delay']; res.setdefault((t['m'], t['s']), []).append(t['W'] / mod - 1)
    outside = sorted([(k, sum(v) / len(v)) for k, v in res.items() if abs(sum(v) / len(v)) > 0.25])
    # best theta per m by pooled W (use mean over curves of W)
    best = {}
    for m in M_LIST:
        cand = {}
        for t in tab:
            if t['m'] == m and t['ok']: cand.setdefault(t['s'], []).append(t['W'])
        best[m] = min(((sum(v) / len(v), s) for s, v in cand.items()))[1]
    return dict(c1=c1, c2=c2, ci_c1=ci[0], ci_c2=ci[1], table=tab, outside=[(list(k), v) for k, v in outside], best_s=best,
                n_total=len(rows), n_ok=sum(1 for r in rows if r[12] == 1))
if __name__ == "__main__":
    curves = json.load(open("curves.json")); rows = load_raw()
    a = analyze(rows, curves)
    json.dump(dict(rows=rows), open("results.json", "w"))
    open("results.z64", "wb").write(base64.b64encode(zlib.compress(json.dumps(dict(rows=rows)).encode(), 9)))
    json.dump(a, open("analysis.json", "w"), indent=1)
    print({k: a[k] for k in ("c1", "c2", "ci_c1", "ci_c2", "n_total", "n_ok", "outside", "best_s")})

import math, random, bisect
HS = (1, 2, 4, 8, 16, 32, 64, 128)
KAPPAS = (1, 10, 100, 1000)
def med(x):
    x = sorted(x); n = len(x); return x[n // 2] if n % 2 else 0.5 * (x[n // 2 - 1] + x[n // 2])
def bootci(vals, f=med, B=2000, seed=11):
    rng = random.Random(seed); n = len(vals)
    xs = sorted(f([vals[rng.randrange(n)] for _ in range(n)]) for _ in range(B))
    return [xs[int(.025 * B)], xs[int(.975 * B)]]
def cost(r, kap, D, h, B, Ds):
    L = math.ceil(math.log2(r)); return L * (kap * (D + h * h) + B + bisect.bisect_right(Ds, D))
def summarize(rows, proxy):
    """rows: dict with r, bin, bmin, nreps, B{H}, cm{kap}=(cost,D,h,t,v,N,B)"""
    res = {'bins': {}}
    for b in sorted({r['bin'] for r in rows}):
        R = [r for r in rows if r['bin'] == b]
        e = dict(n=len(R), median_r=med([r['r'] for r in R]), median_bmin=med([r['bmin'] for r in R]), median_nreps=med([r['nreps'] for r in R]))
        for H in HS:
            v = [r[f'B{H}'] for r in R if r[f'B{H}'] is not None]
            e[f'B{H}'] = dict(n=len(v), median=med(v), ci=bootci(v) if len(v) > 3 else None)
        for kap in KAPPAS:
            v = [r[f'cm{kap}'][0] for r in R]
            e[f'Wcm{kap}'] = dict(median=med(v), ci=bootci(v), Bstar_median=med([r[f'cm{kap}'][6] for r in R]), h_median=med([r[f'cm{kap}'][2] for r in R]), D_median=med([r[f'cm{kap}'][1] for r in R]))
        if b in proxy:
            e['W_random_proxy'] = proxy[b]['random']['W']; e['W_uniform_proxy'] = proxy[b]['uniform']['W']
        res['bins'][b] = e
    xs = [math.log(r['r']) for r in rows]
    for name, ys in (('slope_log_Wcm1_vs_log_r', [math.log(r['cm1'][0]) for r in rows]), ('slope_log_Wcm10_vs_log_r', [math.log(r['cm10'][0]) for r in rows]), ('slope_log_B128_vs_log_r', [math.log(r['B128']) for r in rows])):
        n = len(xs); mx, my = sum(xs) / n, sum(ys) / n
        sl = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
        rng = random.Random(5); sb = []
        for _ in range(2000):
            idx = [rng.randrange(n) for _ in range(n)]
            xb = [xs[i] for i in idx]; yb = [ys[i] for i in idx]
            mxb, myb = sum(xb) / n, sum(yb) / n; den = sum((x - mxb) ** 2 for x in xb)
            if den > 0: sb.append(sum((x - mxb) * (y - myb) for x, y in zip(xb, yb)) / den)
        sb.sort(); res[name] = dict(slope=sl, ci=[sb[int(.025 * len(sb))], sb[int(.975 * len(sb))]])
    return res

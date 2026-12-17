import json, math
import numpy as np
cens = json.load(open('census_out.json')); orders = json.load(open('orders_out.json'))
meta = json.load(open('census_in.json'))['census']
GRID = [50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000]
BINS = ['16-19', '20-23', '24-27', '28-31', '32-35', '36-39', '40-43', '44-44']
rb = {c['r']: c['bin'] for c in meta}
rng = np.random.default_rng(20261217)
R = np.array([c['r'] for c in cens], dtype=float); Bm = np.array([c['Bmin'] for c in cens], dtype=float)
binidx = {b: np.array([i for i, c in enumerate(cens) if rb[c['r']] == b]) for b in BINS}
out = {'bins': {}}
for b in BINS:
    v = Bm[binidx[b]]
    out['bins'][b] = dict(n=len(v), min=int(v.min()), median=float(np.median(v)), mean=round(float(v.mean()), 2), max=int(v.max()))
# fits
x_cep = np.sqrt(np.log(R) * np.log(np.log(R))); y = np.log(Bm); lr = np.log(R); llr = np.log(lr)
def fit_cep(idx): return float((x_cep[idx] * y[idx]).sum() / (x_cep[idx] ** 2).sum())
def fit_pow(idx):
    A = np.vstack([np.ones(len(idx)), lr[idx]]).T; return np.linalg.lstsq(A, y[idx], rcond=None)[0]
def fit_ll(idx):
    A = np.vstack([np.ones(len(idx)), llr[idx]]).T; return np.linalg.lstsq(A, y[idx], rcond=None)[0]
allidx = np.arange(len(cens))
def boot(fn, reps=4000):
    res = []
    for _ in range(reps):
        idx = np.concatenate([rng.choice(binidx[b], len(binidx[b])) for b in BINS]); res.append(fn(idx))
    return np.array(res)
cb = boot(fit_cep); pb = boot(fit_pow); lb = boot(fit_ll)
c0 = fit_cep(allidx); p0 = fit_pow(allidx); l0 = fit_ll(allidx)
def r2(pred): return 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum()
out['fits'] = dict(
    cep_c=c0, cep_c_ci=[float(np.percentile(cb, 2.5)), float(np.percentile(cb, 97.5))], cep_r2=float(r2(c0 * x_cep)),
    pow_intercept=float(p0[0]), pow_slope=float(p0[1]), pow_slope_ci=[float(np.percentile(pb[:, 1], 2.5)), float(np.percentile(pb[:, 1], 97.5))], pow_r2=float(r2(p0[0] + p0[1] * lr)),
    ll_slope=float(l0[1]), ll_slope_ci=[float(np.percentile(lb[:, 1], 2.5)), float(np.percentile(lb[:, 1], 97.5))], ll_r2=float(r2(l0[0] + l0[1] * llr)))
# smoothness rates
U = {b: {B: np.array([cens[i]['smooth_counts'][str(B)] / cens[i]['L'] for i in binidx[b]]) for B in GRID} for b in BINS}
Rn = {b: {B: np.array([orders[i]['smooth_counts'][str(B)] / orders[i]['n'] for i in binidx[b]]) for B in GRID} for b in BINS}
assert all(cens[i]['r'] == orders[i]['r'] for i in range(len(cens)))
def pooled(dct, B):
    w = np.array([len(binidx[b]) for b in BINS], float)
    return sum(wi * dct[b][B].mean() for wi, b in zip(w, BINS)) / w.sum()
out['rates'] = {}
for B in GRID:
    row = {}
    for b in BINS:
        u, rr = U[b][B], Rn[b][B]; nb = len(u); d = []; ra = []
        for _ in range(2000):
            k = rng.integers(0, nb, nb); du, dr = u[k].mean(), rr[k].mean(); d.append(dr - du); ra.append(dr / du if du > 0 else np.nan)
        row[b] = dict(uniform=float(u.mean()), random=float(rr.mean()), diff=float(rr.mean() - u.mean()), diff_ci=[float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))], ratio=float(rr.mean() / u.mean()) if u.mean() > 0 else None, ratio_ci=[float(np.nanpercentile(ra, 2.5)), float(np.nanpercentile(ra, 97.5))])
    pu, pr = pooled(U, B), pooled(Rn, B); d = []; ra = []
    for _ in range(2000):
        ks = {b: rng.integers(0, len(binidx[b]), len(binidx[b])) for b in BINS}
        du = pooled({b: {B: U[b][B][ks[b]]} for b in BINS}, B); dr = pooled({b: {B: Rn[b][B][ks[b]]} for b in BINS}, B); d.append(dr - du); ra.append(dr / du)
    row['pooled'] = dict(uniform=float(pu), random=float(pr), diff=float(pr - pu), diff_ci=[float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))], ratio=float(pr / pu), ratio_ci=[float(np.percentile(ra, 2.5)), float(np.percentile(ra, 97.5))])
    out['rates'][str(B)] = row
# cost proxy W(B;r) = 4 r^(1/4) / p_B + B * ceil(log2 r), r = median of bin
out['proxy'] = {}
for b in BINS:
    rs = R[binidx[b]]; rm = float(np.median(rs)); lg = math.ceil(math.log2(rm))
    row = {}
    for name, dct in (('uniform', U), ('random', Rn)):
        W = {}
        for B in GRID:
            p = dct[b][B].mean()
            W[B] = (4 * rm ** 0.25 / p + B * lg) if p > 0 else None
        feas = {B: w for B, w in W.items() if w is not None}
        Bs = min(feas, key=feas.get)
        # bootstrap argmin
        am = []
        nb = len(binidx[b])
        for _ in range(1000):
            k = rng.integers(0, nb, nb)
            ww = {B: (4 * rm ** 0.25 / dct[b][B][k].mean() + B * lg) for B in GRID if dct[b][B][k].mean() > 0}
            am.append(min(ww, key=ww.get))
        row[name] = dict(Bstar=Bs, W=feas[Bs], at_boundary=(Bs == GRID[-1] or Bs == GRID[0]), Bstar_boot_median=float(np.median(am)), Bstar_boot_range=[int(np.percentile(am, 10)), int(np.percentile(am, 90))])
    out['proxy'][b] = dict(median_r=rm, **row)
json.dump(out, open('summary.json', 'w'), indent=1)
print(json.dumps(out['fits'], indent=1))
for b in BINS: print(b, out['bins'][b], out['proxy'][b]['uniform']['Bstar'], out['proxy'][b]['random']['Bstar'], out['proxy'][b]['uniform']['Bstar_boot_range'], out['proxy'][b]['random']['Bstar_boot_range'])
for B in (50, 500, 5000, 20000):
    p = out['rates'][str(B)]['pooled']; print(B, round(p['uniform'], 4), round(p['random'], 4), [round(z, 4) for z in p['diff_ci']], round(p['ratio'], 3))

import json, math, statistics, random
def wilson(k, n, z=1.96):
    if n == 0: return (0, 0)
    ph = k / n; d = 1 + z * z / n; c = ph + z * z / (2 * n); w = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n))
    return ((c - w) / d, (c + w) / d)
def load(): return json.load(open("results.json"))
def spectrum(R):
    agg = {}
    for x in R['results']:
        if x[0] != "spec": continue
        _, bits, k, s, o = x; a = agg.setdefault((bits, s), dict(steps=0, hist=[0] * 32)); a['steps'] += o['steps']
        for i, v in enumerate(o['hist']): a['hist'][i] += v
    out = {}
    for (bits, s), a in sorted(agg.items()):
        h = a['hist']; n = a['steps']; g = lambda ls: sum(h[l - 1] for l in ls)
        groups = {"2": [2], "4": [4], "6": [6], "8": [8], "even10-32": list(range(10, 33, 2)), "odd": list(range(3, 33, 2)), "all": list(range(2, 33))}
        out[(bits, s)] = dict(steps=n, hist=h, **{k: (g(v), g(v) / n, wilson(g(v), n)) for k, v in groups.items()})
    return out
def cells(R, split):
    c = {}
    for x in R['results']:
        if x[0] == "solve" and x[1] == split:
            _, _, bits, k, s, n, rows = x; c.setdefault((bits, s), []).extend(rows)
    return c
def cmed(rows, r_by):
    pass
def main():
    R = load(); sp = spectrum(R); cur = {(c['bits'], c['k']): c for c in R['curves']}
    rbits = {}
    for c in R['curves']: rbits.setdefault(c['bits'], []).append(c['r'])
    sqr = {b: math.sqrt(sum(rs) / len(rs)) for b, rs in rbits.items()}
    def cvals(rows, b): return [rw[0] / sqr[b] for rw in rows if rw[1]]
    fit = cells(R, "fit"); test = cells(R, "test")
    def feats(b, s, rows):
        d = rows[0][2]; q = sum(sp[(b, s)][k][1] * max(0.0, 1 - min(1.0, L / 2 ** d)) for k, L in (("2", 2), ("4", 4), ("6", 6), ("8", 8)))
        h = sp[(b, s)]['hist']; q += sum(h[l - 1] * max(0.0, 1 - min(1.0, l / 2 ** d)) for l in list(range(3, 33, 2)) + list(range(10, 33, 2))) / sp[(b, s)]['steps']
        W = 20 * 2 ** d; x = q * W; u = (1 - math.exp(-x)) / x if x > 1e-12 else 1.0
        return q, u, 2 ** d
    # fit c_pred = c0 / u^gamma on the FIT seeds (median c per cell), least squares on log scale
    cellsf = [(b, s) for b in (24, 28, 32, 36) for s in (16, 32, 64, 128)]
    def pred(c0, kap, b, s, rows):
        q, u, p2 = feats(b, s, rows); return c0 / u ** kap
    best = None
    for c0 in [0.6 + 0.02 * i for i in range(60)]:
        for kap in [0.5 + 0.01 * i for i in range(150)]:
            err = sum((math.log(pred(c0, kap, b, s, fit[(b, s)])) - math.log(statistics.median(cvals(fit[(b, s)], b)))) ** 2 for b, s in cellsf if cvals(fit[(b, s)], b))
            if best is None or err < best[0]: best = (err, c0, kap)
    _, c0, kap = best
    table = []; rng = random.Random(3)
    for b, s in cellsf:
        rows = test[(b, s)]; v = cvals(rows, b); med = statistics.median(v); fails = len(rows) - len(v)
        bs = sorted(statistics.median([v[rng.randrange(len(v))] for _ in v]) for _ in range(2000)); lo, hi = bs[50], bs[1949]
        pr = pred(c0, kap, b, s, rows); q, u, p2 = feats(b, s, rows)
        table.append(dict(bits=b, s=s, n=len(v), failed=fails, median_c=med, ci=[lo, hi], pred_c=pr, rel_err=pr / med - 1, q_eff=q, u=u, d=int(math.log2(p2))))
    return dict(spec={f"{b},{s}": {k: (v if k in ("steps", "hist") else [v[0], v[1], list(v[2])]) for k, v in d.items()} for (b, s), d in sp.items()}, fit=dict(c0=c0, gamma=kap), table=table)
if __name__ == "__main__":
    a = main(); json.dump(a, open("analysis.json", "w"), indent=1)
    for t in a['table']: print(t['bits'], t['s'], t['n'], t['failed'], round(t['median_c'], 2), [round(x, 2) for x in t['ci']], round(t['pred_c'], 2), f"{t['rel_err']:+.0%}", f"q={t['q_eff']:.2e} u={t['u']:.2f}")
    print(a['fit'])
    for k, d in a['spec'].items(): print(k, d['steps'], [d[g][0] for g in ("2", "4", "6", "8", "even10-32", "odd")], round(d['all'][1] * 1e6, 2))

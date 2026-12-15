import json, math, random, zlib, base64
RF = ["n", "rec", "ver", "cens", "ops", "look", "esc", "dps", "starts", "coll", "bad"]
def startcost(logw): return 1.5 * logw + 1
def load(path="results.z64"):
    D = json.loads(zlib.decompress(base64.b64decode(open(path).read())))
    rows = []
    for g in D['groups']:
        for r in g['rows']:
            w = dict(zip(RF, r)); w.update(curve=g['curve'], logw=g['logw'], v=g['v'], s=g['s'], db=g['db'], K=g['K']); rows.append(w)
    return dict(curves=D['curves'], rows=rows, tune=D['tune'])
def okrow(w): return bool(w['ver']) and not w['cens']
def est(L, sc=0.0):
    k = sum(1 for w in L if okrow(w)); return sum(w['ops'] + sc * w['starts'] for w in L) / k if k else None
def boot(L, sc, rng, B):
    n = len(L); xs = []
    for _ in range(B):
        e = est([L[rng.randrange(n)] for _ in range(n)], sc)
        if e is not None: xs.append(e)
    xs.sort(); return xs[int(.025 * len(xs))], xs[min(len(xs) - 1, int(.975 * len(xs)))]
VN = {0: "kangaroo_tame_wild", 1: "gs_symmetric_negation", 2: "plain_rho"}
def build(R, B=1000):
    cs = R['curves']; rng = random.Random(970); cell = {}
    for w in R['rows']: cell.setdefault((w['curve'], w['logw'], w['v']), []).append(w)
    out = dict(cells={}, fits={}, rho={}, crossover={}, tune_best={})
    for (ci, lw, v), L in sorted(cell.items()):
        sc = startcost(lw) if v < 2 else 1.5 * math.log2(cs[ci]['r']) + 1
        w_ = 2.0 ** lw if v < 2 else cs[ci]['r']; sq = math.sqrt(w_); e = est(L); et = est(L, sc)
        lo, hi = boot(L, 0.0, rng, B); lot, hit = boot(L, sc, rng, B)
        key = f"{ci},{lw},{VN[v]}"
        out['cells'][key] = dict(curve=ci, k=cs[ci]['bits'], logw=lw, variant=VN[v], n=len(L), verified=sum(1 for w in L if okrow(w)), censored=sum(1 for w in L if w['cens']), bad=sum(w['bad'] for w in L),
            s=L[0]['s'], db=L[0]['db'], K=L[0]['K'], mean_steps=e, c=e / sq, c_ci=[lo / sq, hi / sq], mean_total=et, c_total=et / sq, c_total_ci=[lot / sq, hit / sq],
            starts=sum(w['starts'] for w in L) / len(L), dps=sum(w['dps'] for w in L) / len(L), esc_per_step=sum(w['esc'] for w in L) / max(1, sum(w['ops'] for w in L)), look_per_step=sum(w['look'] for w in L) / max(1, sum(w['ops'] for w in L)))
    for ci, c in enumerate(cs):
        a = out['cells'][f"{ci},0,plain_rho"]; out['rho'][str(ci)] = dict(k=c['bits'], c=a['c'], c_ci=a['c_ci'], mean_total=a['mean_total'], mean_steps=a['mean_steps'])
    for ci in range(len(cs)):
        for v in (0, 1):
            pts = [(lw, out['cells'][f"{ci},{lw},{VN[v]}"]) for lw in (20, 24, 28, 32) if f"{ci},{lw},{VN[v]}" in out['cells']]
            for metric in ('mean_steps', 'mean_total'):
                xs = [lw * math.log(2) for lw, _ in pts]; ys = [math.log(cc[metric]) for _, cc in pts]
                def slope(xs, ys):
                    mx = sum(xs) / len(xs); my = sum(ys) / len(ys); return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
                sl = slope(xs, ys); bs = []
                for _ in range(B // 5):
                    ys_b = []
                    for lw, _c in pts:
                        L = cell[(ci, lw, v)]; sc = startcost(lw) if metric == 'mean_total' else 0.0
                        e = est([L[rng.randrange(len(L))] for _ in range(len(L))], sc); ys_b.append(math.log(e))
                    bs.append(slope(xs, ys_b))
                bs.sort(); out['fits'][f"{ci},{VN[v]},{metric}"] = dict(slope=sl, ci=[bs[int(.025 * len(bs))], bs[int(.975 * len(bs))]])
            # crossover: kangaroo total cost c_total*sqrt(w) equals rho total cost
            ctot = sum(out['cells'][f"{ci},{lw},{VN[v]}"]['c_total'] for lw, _ in pts) / len(pts)
            rho_t = out['rho'][str(ci)]['mean_total']; wstar = (rho_t / ctot) ** 2
            out['crossover'][f"{ci},{VN[v]}"] = dict(c_total_mean=ctot, w_star=wstar, w_star_over_r=wstar / cs[ci]['r'], log2_w_star=math.log2(wstar), log2_r=math.log2(cs[ci]['r']))
    for r_ in R['tune']:
        pass
    tb = {}
    for t in R['tune']:
        ci, lw, v, s, db, K, n, ok, so, ss = t; key = (ci, lw, v)
        if ok == 0: continue
        tot = (so + startcost(lw) * ss) / ok
        if key not in tb or tot < tb[key][0]: tb[key] = (tot, s, db, K, n, ok)
    out['tune_best'] = {f"{k[0]},{k[1]},{VN[k[2]]}": dict(total=v[0], s=v[1], db=v[2], K=v[3]) for k, v in tb.items()}
    out['tune_edges'] = {}
    return out
if __name__ == "__main__":
    R = load(); A = build(R); json.dump(A, open("analysis.json", "w"), separators=(",", ":"))
    for k, v in A['cells'].items(): print(k, v['verified'], v['n'], 'c', round(v['c'], 3), [round(x, 3) for x in v['c_ci']], 'c_total', round(v['c_total'], 3), 's/db/K', v['s'], v['db'], v['K'])
    for k, v in A['fits'].items(): print(k, round(v['slope'], 3), [round(x, 3) for x in v['ci']])
    for k, v in A['crossover'].items(): print(k, {a: round(b, 4) for a, b in v.items()})

import json, math, random, statistics as st
VN = ["g2_noesc", "g2_esc", "g6_noesc", "g6_esc4", "g6_esc6", "g6_phi", "g2_noesc_cap4", "g6_noesc_cap4", "g2_esc4", "g2_esc6"]
FIELDS_OLD = ["curve", "v", "n", "rec", "cens", "ops", "look", "esc", "dps", "starts", "cap", "waste", "trn", "trs", "trq", "trmax", "coll", "fruit", "samp", "c0", "c1", "c2", "c3", "c4", "c5", "c6", "db"]
PF = ["n", "ok", "cens", "ops", "look", "esc", "starts", "cap", "waste", "trn", "trs", "samp", "c1", "c2", "c3", "c4", "c5", "c6", "Qx", "dn"]
def load(path="results.z85"):
    import zlib, base64
    D = json.loads(zlib.decompress(base64.b85decode(open(path).read())))
    def expand(groups):
        rows = []
        for g in groups:
            for r in g['rows']:
                w = dict(zip(PF, r)); w['curve'] = g['curve']; w['v'] = g['v']; w['db'] = g['db']; w['rec'] = 0 if w['cens'] else (w['n'] + w['dn']) % D['curves'][g['curve']]['r']
                w['c0'] = w['samp'] - sum(w['c%d' % i] for i in range(1, 7)); rows.append(w)
        return rows
    return dict(curves=D['curves'], rows=expand(D['groups']), tune=expand(D['tune']))
def okrow(w): return w['rec'] == w['n'] and not w['cens']
def est(L, sw=0):
    v = sum(1 for w in L if okrow(w)); return sum(w['ops'] + sw * w['starts'] for w in L) / v if v else None
def boot_est(L, rng, B):
    n = len(L); xs = []
    for _ in range(B):
        e = est([L[rng.randrange(n)] for _ in range(n)])
        if e is not None: xs.append(e)
    xs.sort(); return (xs[int(.025 * len(xs))], xs[min(len(xs) - 1, int(.975 * len(xs)))]) if xs else (None, None)
def boot_mean(x, rng, B=1000):
    n = len(x); ms = sorted(sum(x[rng.randrange(n)] for _ in range(n)) / n for _ in range(B)); return ms[int(.025 * B)], ms[int(.975 * B)]
def build(R, B=1000):
    cs = R['curves']; rows = R['rows']; out = {"cells": {}, "ratios": {}}
    rng = random.Random(95001)
    cell = {}
    for w in rows: cell.setdefault((w['curve'], w['v']), []).append(w)
    for (ci, v), L in sorted(cell.items()):
        r = cs[ci]['r']; k = cs[ci]['bits']; n = len(L); ok = [w for w in L if okrow(w)]
        ops = [w['ops'] for w in ok]
        if not ok: continue
        mean = est(L); lo, hi = boot_est(L, rng, B)
        sq = math.sqrt(r); samp = sum(w['samp'] for w in L); steps = sum(w['ops'] for w in L)
        trn = sum(w['trn'] for w in L); trs = sum(w['trs'] for w in L); 
        tm = trs / trn; tsd = 0.0
        cyc = [sum(w['c%d' % i] for w in L) / samp for i in range(7)]
        key = f"{k},{VN[v]}"
        out["cells"][key] = dict(k=k, variant=VN[v], n=n, verified=len(ok), cens=sum(w['cens'] for w in L), mean_ops=mean, ci=[lo, hi], median_ops_verified=st.median(ops),
            c=mean / sq, c_ci=[lo / sq, hi / sq], plain_speedup=math.sqrt(math.pi * r / 2) / mean, plain_speedup_ci=[math.sqrt(math.pi * r / 2) / hi, math.sqrt(math.pi * r / 2) / lo],
            look_per_step=sum(w['look'] for w in L) / steps, esc_per_step=sum(w['esc'] for w in L) / steps, waste_frac=sum(w['waste'] for w in L) / steps,
            cap_per_solve=sum(w['cap'] for w in L) / n, starts_per_solve=sum(w['starts'] for w in L) / n, 
            trail_mean=tm, trail_sd=tsd, db=L[0]['db'], trail_over_2d=tm / 2 ** L[0]['db'],
            
            cyc_none=cyc[0], cyc_len={str(i): cyc[i] for i in range(1, 7)}, samples=samp)
    for k in sorted({c['bits'] for c in cs}):
        ci = [i for i, c in enumerate(cs) if c['bits'] == k][0]
        for v in range(len(VN)):
            for ref in (1, 8, 9, 0, 6):
                if v == ref or (ci, v) not in cell or (ci, ref) not in cell: continue
                a, b_ = cell[(ci, v)], cell[(ci, ref)]
                if est(a) is None or est(b_) is None: continue
                rs = []
                for _ in range(B):
                    ea = est([a[rng.randrange(len(a))] for _ in range(len(a))]); eb = est([b_[rng.randrange(len(b_))] for _ in range(len(b_))])
                    if ea and eb: rs.append(eb / ea)
                rs.sort(); out["ratios"][f"{k},{VN[v]},vs_{VN[ref]}"] = dict(point=est(b_) / est(a), ci=[rs[int(.025 * len(rs))], rs[int(.975 * len(rs))]], n=len(rs))
    tun = {}
    for w in R.get('tune', []): tun.setdefault((w['curve'], w['v'], w['db']), []).append(w)
    out["tune"] = {}
    for (ci, v, db), L in sorted(tun.items()):
        e = est(L)
        if e is None: continue
        out["tune"][f"{cs[ci]['bits']},{VN[v]},{db}"] = dict(n=len(L), verified=sum(1 for w in L if okrow(w)), mean_ops=e, c=e / math.sqrt(cs[ci]['r']), waste_frac=sum(w['waste'] for w in L) / sum(w['ops'] for w in L), starts_per_solve=sum(w['starts'] for w in L) / len(L))
    out["tuned_ratio"] = {}
    for metric in ("steps", "steps_plus_start"):
        for k in sorted({c['bits'] for c in cs}):
            ci = [i for i, c in enumerate(cs) if c['bits'] == k][0]; sw = 0 if metric == "steps" else 3 * k + 1
            best = {}
            for v in (4, 5, 9):
                cand = [(est(L, sw), db, L) for (c2, v2, db), L in tun.items() if c2 == ci and v2 == v and est(L, sw) is not None]
                if cand: best[v] = min(cand, key=lambda t: t[0])
            for v in (4, 5):
                if v in best and 9 in best:
                    a, b_ = best[v][2], best[9][2]; rs = []
                    for _ in range(B):
                        ea = est([a[rng.randrange(len(a))] for _ in range(len(a))], sw); eb = est([b_[rng.randrange(len(b_))] for _ in range(len(b_))], sw)
                        if ea and eb: rs.append(eb / ea)
                    rs.sort(); out["tuned_ratio"][f"{metric},{k},{VN[v]},vs_{VN[9]}"] = dict(point=best[9][0] / best[v][0], ci=[rs[int(.025 * len(rs))], rs[int(.975 * len(rs))]], db_num=best[v][1], db_den=best[9][1], c_num=best[v][0] / math.sqrt(cs[ci]['r']), c_den=best[9][0] / math.sqrt(cs[ci]['r']))
    return out
if __name__ == "__main__":
    R = load(); A = build(R); json.dump(A, open("analysis.json", "w"), separators=(",", ":"))
    for k, v in A["cells"].items(): print(k, v['n'], v['verified'], round(v['c'], 3), [round(x, 3) for x in v['c_ci']], 'plain_sp', round(v['plain_speedup'], 3), 'waste', round(v['waste_frac'], 3), 'cyc', {a: round(b, 4) for a, b in v['cyc_len'].items() if b > 0})
    for k, v in A["ratios"].items():
        if k.endswith("vs_g2_esc"): print(k, round(v['point'], 3), [round(x, 3) for x in v['ci']])

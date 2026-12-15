import json, math, random, zlib, base64
from math import comb
HF = ["n", "rec", "ver", "adds_hit", "adds_full", "lookups", "inserts", "peak", "formula_ok", "splits_at_hit", "nsplit"]
RF = ["n", "rec", "ver", "cens", "ops", "starts", "dps", "esc"]
def formula(m, h):
    N = m // 2; adds = look = ins = peak = 0
    for a in range(h + 1):
        b = h - a
        if a > N or b > N: continue
        A, B = comb(N, a), comb(N, b); kt, kl = (a, b) if A <= B else (b, a)
        adds += (comb(N + 1, kt) - 1 if kt > 0 else 0) + (comb(N + 1, kl) - 1 if kl > 0 else 0); ins += min(A, B); look += max(A, B); peak = max(peak, min(A, B))
    return adds, look, ins, peak
def load(path="results.z64"):
    D = json.loads(zlib.decompress(base64.b64decode(open(path).read()))); rows = []
    for g in D['groups']:
        for r in g['rows']:
            w = dict(zip(HF if g['h'] >= 0 else RF, r)); w.update(curve=g['curve'], m=g['m'], h=g['h']); rows.append(w)
    return dict(curves=D['curves'], rows=rows)
def boot_mean(x, rng, B):
    n = len(x); ms = sorted(sum(x[rng.randrange(n)] for _ in range(n)) / n for _ in range(B)); return ms[int(.025 * B)], ms[int(.975 * B)]
def build(R, B=1000):
    cs = R['curves']; rng = random.Random(971); out = dict(cells={}, rho={}, crossover={}, fits={}); cell = {}
    for w in R['rows']: cell.setdefault((w['curve'], w['h']), []).append(w)
    for ci, c in enumerate(cs):
        L = cell[(ci, -1)]; ok = [w for w in L if w['ver'] and not w['cens']]; ops = [w['ops'] for w in L]
        mean = sum(ops) / len(ok); lo, hi = boot_mean(ops, rng, B); lo, hi = lo * len(L) / len(ok), hi * len(L) / len(ok)
        out['rho'][str(ci)] = dict(m=c['bits'] - 1, r=c['r'], n=len(L), verified=len(ok), mean=mean, ci=[lo, hi], c=mean / math.sqrt(c['r']), c_ci=[lo / math.sqrt(c['r']), hi / math.sqrt(c['r'])])
    for (ci, h), L in sorted(cell.items()):
        if h < 0: continue
        m = cs[ci]['bits'] - 1; hit = [w['adds_hit'] for w in L]; lo, hi = boot_mean(hit, rng, B); info = 2 * comb(m, h); sq = math.sqrt(info)
        F = L[0]['adds_full']; fa, fl, fi, fp = formula(m, h)
        out['cells'][f"{ci},{h}"] = dict(curve=ci, m=m, h=h, n=len(L), verified=sum(1 for w in L if w['ver'] and w['rec'] == w['n']), formula_mismatch=sum(1 for w in L if w['adds_full'] != fa or w['lookups'] != fl or w['inserts'] != fi or w['peak'] != fp or not w['formula_ok']),
            adds_full=F, lookups=fl, table_peak=fp, mean_hit=sum(hit) / len(L), hit_ci=[lo, hi], hit_over_full=sum(hit) / len(L) / F, info_bound=sq, full_over_info=F / sq, hit_over_info=sum(hit) / len(L) / sq,
            sets=comb(m, h), vs_rho_full=F / out['rho'][str(ci)]['mean'], vs_rho_hit=sum(hit) / len(L) / out['rho'][str(ci)]['mean'])
    # crossover: largest h whose exact full-enumeration cost (formula, all integer h) and mean first-hit cost stay below the plain rho mean, per curve, with rho bootstrap
    for ci, c in enumerate(cs):
        m = c['bits'] - 1; rho = out['rho'][str(ci)]
        def hstar(rm, fn):
            best = 0
            for h in range(1, m + 1):
                if fn(h) <= rm: best = h
                else: break
            return best
        full = lambda h: formula(m, h)[0]
        hits = {h: out['cells'][f"{ci},{h}"]['mean_hit'] for h in (2, 3, 4, 6, 8, 12, 16, 20) if f"{ci},{h}" in out['cells']}
        def bracket(rm):  # grid values (h_lo, h_hi): last grid weight in the increasing branch whose measured first-hit mean is <= rho mean, and the next grid weight above it
            ks = sorted(h for h in hits if h <= m // 2); lo = 0; hi = ks[-1]
            for i, h in enumerate(ks):
                if hits[h] <= rm: lo = h
                else: hi = h; break
            return [lo, hi]
        hit_interp = None
        rl = []
        for _ in range(B // 2):
            L = [w for w in cell[(ci, -1)]]; Ls = [L[rng.randrange(len(L))] for _ in L]; ok = sum(1 for w in Ls if w['ver'] and not w['cens'])
            rl.append(sum(w['ops'] for w in Ls) / max(1, ok))
        rl.sort()
        out['crossover'][str(ci)] = dict(m=m, rho_mean=rho['mean'], h_star_full=hstar(rho['mean'], full), h_star_full_ci=[hstar(rl[int(.025 * len(rl))], full), hstar(rl[int(.975 * len(rl))], full)],
            hit_bracket=bracket(rho['mean']), hit_bracket_ci=[bracket(rl[int(.025 * len(rl))]), bracket(rl[int(.975 * len(rl))])])
    for ci in range(len(cs)):
        pts = [v for k, v in out['cells'].items() if v['curve'] == ci]
        xs = [math.log(v['info_bound']) for v in pts]; ys = [math.log(v['adds_full']) for v in pts]
        mx = sum(xs) / len(xs); my = sum(ys) / len(ys); sl = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
        out['fits'][str(ci)] = dict(slope=sl, ratio_min=min(v['full_over_info'] for v in pts), ratio_max=max(v['full_over_info'] for v in pts))
    return out
if __name__ == "__main__":
    R = load(); A = build(R); json.dump(A, open("analysis.json", "w"), separators=(",", ":"))
    for k, v in A['crossover'].items(): print(k, v)
    for k, v in A['rho'].items(): print(k, round(v['c'], 3), v['verified'], v['n'])

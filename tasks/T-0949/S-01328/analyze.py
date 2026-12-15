import json, math, random, statistics as st
import model
FAST = False
def boot(xs, f, B=1000, seed=7):
    if FAST: return None, None
    rg = random.Random(seed); n = len(xs); v = sorted(f([xs[rg.randrange(n)] for _ in range(n)]) for _ in range(B))
    return v[int(0.025 * B)], v[int(0.975 * B) - 1]
def slope(xy):
    xs = [math.log(x) for x, _ in xy]; ys = [math.log(y) for _, y in xy]; mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
    return sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / sum((a - mx) ** 2 for a in xs)
MS = (1, 2, 4, 8, 16, 32); BETAS = (0.5, 1, 2, 4, 8, 16); DB = {24: 6, 28: 8, 32: 10}
def build(R):
    cs = R['curves']; out = {"J": {}, "R": {}, "fit": {}, "be": {}}
    J = {}; Rr = {}
    for res in R['results']:
        c = cs[res['curve']]; k = c['bits']; N = c['r'] / 6
        for row in res['rows']:
            if res['mode'] == 'J': J.setdefault((k, res['par']), []).append((row, N, c))
            else: Rr.setdefault((k, res['par']), []).append((row, N, c))
    for (k, M), L in sorted(J.items()):
        ops = [r['ops'] for r, N, c in L]; ref = [r['ops'] / math.sqrt(M * math.pi * N / 2) for r, N, c in L]
        refN = [r['ops'] / math.sqrt(M * N) for r, N, c in L]
        tot_with_look = [r['ops'] + r['look'] for r, N, c in L]
        out["J"][f"{k},{M}"] = dict(n=len(L), solved=sum(r['solved'] for r, _, _ in L), ver=sum(r['ver'] for r, _, _ in L), wrong=sum(r['wrong'] for r, _, _ in L),
            cens=sum(1 for r, _, _ in L if r['cens']), mean_ops=st.mean(ops), med_ops=st.median(ops),
            ratio_pi=st.mean(ref), ratio_pi_ci=boot(ref, st.mean), med_ratio_pi=st.median(ref), ratio_N=st.mean(refN), ratio_N_ci=boot(refN, st.mean),
            amort=st.mean(r['ops'] / M for r, _, _ in L), dps=st.mean(r['dps'] for r, _, _ in L), waste_frac=st.mean(r['waste'] / max(1, r['ops'] + r['waste']) for r, _, _ in L),
            look_ratio=st.mean(r['look'] / max(1, r['ops']) for r, _, _ in L), starts=st.mean(r['starts'] for r, _, _ in L),
            cross_frac=st.mean(r['wx'] / max(1, r['coll'] - r['fruit']) for r, _, _ in L),
            first_N=st.mean(r['ofirst'] / math.sqrt(M * N) for r, N, c in L), half_N=st.mean(r['ohalf'] / math.sqrt(M * N) for r, N, c in L),
            coll_eff=st.mean(r['coll'] for r, N, c in L) / st.mean(r['ops'] ** 2 / (2 * N) for r, N, c in L),
            c_sqrt_r=st.mean(r['ops'] / math.sqrt(c['r']) for r, N, c in L), c_sqrt_r_ci=boot([r['ops'] / math.sqrt(c['r']) for r, N, c in L], st.mean))
    for k in (24, 28, 32):
        # exponent of mean ops in M with bootstrap over campaigns (resample within each M cell)
        cells = [(M, J[(k, M)]) for M in MS]
        def fit(sample):
            return slope([(M, st.mean(r['ops'] / math.sqrt(1.0) for r in rows)) for M, rows in sample])
        rg = random.Random(11); base = slope([(M, st.mean(r['ops'] / (N / 1) ** 0.5 for r, N, c in L)) for M, L in cells])
        bs = []
        for _ in range(0 if FAST else 500):
            xy = []
            for M, L in cells:
                s = [L[rg.randrange(len(L))] for _ in range(len(L))]; xy.append((M, st.mean(r['ops'] / N ** 0.5 for r, N, c in s)))
            bs.append(slope(xy))
        bs.sort(); out["fit"][str(k)] = dict(exponent=base, ci=[bs[12], bs[487]] if bs else None, sp_M1=st.mean(r['ops'] for r, N, c in J[(k, 1)]))
    for (k, b), L in sorted(Rr.items()):
        D = [r['D'] for r, N, c in L]; B = [r['B'] for r, N, c in L]
        onl = [x for r, N, c in L for x in r['online']]; sq = [math.sqrt(N) for r, N, c in L for _ in r['online']]
        Nn = [N for r, N, c in L for _ in r['online']]
        theta = 2.0 ** -DB[k]
        kap = [o * d_ / (N * theta) for (r, N, c) in L for d_ in [r['D']] for o in r['online']]
        out["R"][f"{k},{b}"] = dict(n=len(L), targets=len(onl), ver=sum(r['ver'] for r, _, _ in L), cens=sum(r['cens'] for r, _, _ in L),
            B_mean=st.mean(B), B_over_sqrtN=st.mean(x / s for x, s in zip(B, [math.sqrt(N) for r, N, c in L])), D_mean=st.mean(D),
            online_mean=st.mean(onl), online_med=st.median(onl), online_ci=boot(onl, st.mean), online_over_sqrtN=st.mean(o / s for o, s in zip(onl, sq)),
            kappa=st.mean(kap), kappa_ci=boot(kap, st.mean))
    # break-even: reusable total(M)=B+M*online vs M independent single-target runs (c1 from J M=1) and vs joint J(M)
    for k in (24, 28, 32):
        c1 = out["fit"][str(k)]['sp_M1']
        for b in BETAS:
            R_ = out["R"][f"{k},{b}"]; Bm = R_['B_mean']; om = R_['online_mean']
            Ms = [M for M in range(1, 100000) if Bm + M * om < M * c1]
            mstar = Ms[0] if Ms else None
            tot = {M: Bm + M * om for M in MS}
            vsJ = [M for M in range(1, 100000) if Bm + M * om < out["J"][f"{k},32"]['mean_ops'] * (M / 32) ** 0.5]  # crude: vs sqrt scaling extrapolated
            out["be"][f"{k},{b}"] = dict(c1=c1, breakeven_vs_independent=mstar, total_at_M={str(M): tot[M] for M in MS}, joint_at_M={str(M): out["J"][f"{k},{M}"]['mean_ops'] for M in MS})
    mod = {}
    for M in MS:
        sa, ha, fa = model.sim(M, 400, seed=3)
        mod[str(M)] = dict(all_N=math.sqrt(2 * sa / M), half_N=math.sqrt(2 * ha / M), first_N=math.sqrt(2 * fa / M))
    out["model"] = mod
    for k in (24, 28, 32):
        for M in MS:
            c = out["J"][f"{k},{M}"]; c["model_all_N"] = mod[str(M)]["all_N"]; c["ratio_to_model"] = c["ratio_N"] / mod[str(M)]["all_N"]
    # best beta per M for reusable regime and comparison with joint
    out["best"] = {}
    for k in (24, 28, 32):
        c1 = out["J"][f"{k},1"]['mean_ops']
        for M in MS:
            cand = [(out["R"][f"{k},{b}"]['B_mean'] + M * out["R"][f"{k},{b}"]['online_mean'], b) for b in BETAS]
            tot, b = min(cand)
            out["best"][f"{k},{M}"] = dict(beta=b, total=tot, independent=M * c1, joint=out["J"][f"{k},{M}"]['mean_ops'], over_joint=tot / out["J"][f"{k},{M}"]['mean_ops'], over_indep=tot / (M * c1),
                                          D=out["R"][f"{k},{b}"]['D_mean'])
    return out
if __name__ == "__main__":
    R = json.load(open("results.json")); A = build(R); json.dump(A, open("analysis.json", "w"), separators=(",", ":"))
    for k, v in A["J"].items(): print(k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items() if a in ("n", "ver", "cens", "mean_ops", "ratio_pi", "ratio_N", "amort", "dps", "waste_frac")})
    print(A["fit"])

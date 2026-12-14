import json, math, statistics
def wilson(k, n, z=1.96):
    ph = k / n; d = 1 + z * z / n; c = ph + z * z / (2 * n); w = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)); return (max(0.0, (c - w) / d), min(1.0, (c + w) / d))
GRID = {36: [0.0625 * 2 ** i for i in range(8)], 40: [0.0625 * 2 ** i for i in range(7)]}
def fit_tau(hits, xs, n):
    """MLE of tau in P(hit)=1-exp(-tau x); hits[i] successes of n trials at xs[i]; grid + refinement"""
    def ll(t):
        s = 0.0
        for h, x in zip(hits, xs):
            pr = min(max(1 - math.exp(-t * x), 1e-12), 1 - 1e-12); s += h * math.log(pr) + (n - h) * math.log(1 - pr)
        return s
    best = max((ll(0.005 * i), 0.005 * i) for i in range(1, 600)); lo = best[1]
    ts = [lo - 0.005 + 0.0001 * i for i in range(101) if lo - 0.005 + 0.0001 * i > 0]
    return max(ts, key=ll), None
def build(R):
    cells = {}
    for res in R['results']:
        key = (res['bits'], res['s'], res['esc']); c = cells.setdefault(key, dict(trials=[], sq=[]))
        c['trials'] += res['trials']; c['sq'].append(res['sqrtN'])
    out = {}
    for (bits, s, esc), c in sorted(cells.items()):
        T = c['trials']; n = len(T); xs = GRID[bits]; sq = sum(c['sq']) / len(c['sq'])
        # hit(D) <=> table index m < D with D = x * sqrt(N) (per curve its own sqrtN)
        per = []
        for res in R['results']:
            if (res['bits'], res['s'], res['esc']) == (bits, s, esc):
                for tr in res['trials']: per.append((tr['m'], res['sqrtN'], tr['ver'], tr['cap']))
        rows = []
        for x in xs:
            h = sum(1 for m, sqn, v, cap in per if m >= 0 and m < x * sqn and v == 1)
            rows.append((x, h, n, h / n, wilson(h, n), 1 - math.exp(-x)))
        tau, _ = fit_tau([r[1] for r in rows], xs, n)
        import random
        rng = random.Random(11); bs = []
        for _ in range(200):
            smp = [per[rng.randrange(n)] for _ in range(n)]
            hh = [sum(1 for m, sqn, v, cap in smp if m >= 0 and m < x * sqn and v == 1) for x in xs]
            bs.append(fit_tau(hh, xs, n)[0])
        bs.sort(); tci = (bs[5], bs[194])
        caps = sorted(cap / sqn for m, sqn, v, cap in per)
        out[f"{bits},{s},{esc}"] = dict(n=n, rows=rows, tau=tau, tau_ci=tci, cap_median=caps[n // 2], cap_full=sum(1 for c_ in caps if c_ >= 0.999) / n,
                                         unver=sum(1 for m, sqn, v, cap in per if m >= 0 and v != 1))
    return out
if __name__ == "__main__":
    R = json.load(open("results.json")); A = build(R); json.dump(A, open("analysis.json", "w"), indent=1)
    for k, v in A.items():
        last = v['rows'][-1]; print(k, v['n'], "tau %.3f [%.3f,%.3f]" % (v['tau'], *v['tau_ci']), "hit@x=%.2f: %.3f [%.3f,%.3f] pred %.4f" % (last[0], last[3], *last[4], last[5]), "cap_med %.3f full %.2f unver %d" % (v['cap_median'], v['cap_full'], v['unver']))

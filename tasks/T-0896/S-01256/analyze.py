import json, math, random, sys
def boot(xs, f, B=2000, seed=5):
    rng = random.Random(seed); n = len(xs); v = sorted(f([xs[rng.randrange(n)] for _ in range(n)]) for _ in range(B))
    return v[int(.025 * B)], v[int(.975 * B)]
mean = lambda a: sum(a) / len(a)
def analyze(res):
    out = []
    for c in res:
        g = [r[2] for r in c['rows']['G6']]; h = [r[2] for r in c['rows']['H']]
        pairs = list(zip(g, h)); pred = math.sqrt(c['H'] / 6)
        ratio = lambda ps: mean([b for a, b in ps]) / mean([a for a, b in ps])
        # steps proxy: ops_H / ordmu
        out.append(dict(r=c['r'], H=c['H'], ordmu=c['ordmu'], n=len(g), ops_G6=mean(g), ci_G6=boot(g, mean), ops_H=mean(h), ci_H=boot(h, mean),
            ratio=ratio(pairs), ci_ratio=boot(pairs, ratio), pred_steps_gain=pred, pred_ratio_net=c['ordmu'] / pred,
            ratio_over_pred=ratio(pairs) / (c['ordmu'] / pred)))
    return out
if __name__ == "__main__":
    a = analyze(json.load(open("results.json"))); json.dump(a, open("analysis.json", "w"), indent=1)
    for x in a: print(x['r'], x['H'], x['ordmu'], round(x['ops_G6'], 1), round(x['ops_H'], 1), round(x['ratio'], 2), [round(t, 2) for t in x['ci_ratio']], round(x['pred_ratio_net'], 2), round(x['ratio_over_pred'], 2))

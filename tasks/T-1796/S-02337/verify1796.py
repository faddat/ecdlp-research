#!/usr/bin/env python3
# T-1796 verifier: DB=2 DP-lag attribution arm. Stdlib only, deterministic.
# Recomputes from data1768_db2.jsonl + curves1666.json: per-target normalized
# additions per m, KS prediction sqrt(pi/(2m)), m=32 excess ratio with fixed-seed
# cluster bootstrap CIs (resampling the 20 sessions per size), verdict on the
# <= 1.15x bound, and the fitted sqrt(m) slope via log-log regression.
import json, math, random, statistics

def is_prime(n):
    if n < 2: return False
    for pp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % pp == 0: return n == pp
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

curves = json.load(open('curves1666.json'))
rows = [json.loads(l) for l in open('data1768_db2.jsonl')]
out = {}
# light certification of the curves used
for bits in ('30', '34'):
    for c in curves[bits]:
        p, r = c['p'], c['r']
        bi = int(bits)
        assert (1 << (bi - 4)) < p < (1 << (bi + 3))
        assert is_prime(p)
        assert is_prime(r)
        okh = any(abs(cf * r - (p + 1)) <= 2 * math.isqrt(p) for cf in range(1, 13))
        assert okh  # Hasse bound holds for the subgroup order times its cofactor
# recompute per-cell statistics
summary = {}
slopes = {}
rng_master = random.Random(1796000)
for bits in ('30', '34'):
    rs = [x for x in rows if x['bits'] == int(bits)]
    assert len(rs) == 120 and all(x['verified'] == 1 for x in rs)
    # 20 sessions per size: clusters by (ci, sess)
    cl = {}
    for x in rs:
        cl.setdefault((x['ci'], x['sess']), []).append(x)
    assert len(cl) == 20
    per = {}
    for m in (1, 2, 4, 8, 16, 32):
        vals = [x['additions'] / x['m'] / math.sqrt(curves[bits][x['ci']]['r']) for x in rs if x['m'] == m]
        pred = math.sqrt(math.pi / (2 * m))
        per[m] = {'per': statistics.mean(vals), 'pred': pred,
                  'ratio': statistics.mean(vals) / pred}
    # cluster bootstrap over the 20 sessions
    rng = random.Random(1796000 + int(bits))
    clusters = list(cl.values())
    bm = {}
    for m in (1, 2, 4, 8, 16, 32):
        vals = []
        for _ in range(2000):
            sm = []
            for _ in range(len(clusters)):
                cc = clusters[rng.randrange(len(clusters))]
                sm += [y for y in cc if y['m'] == m]
            vv = [y['additions'] / y['m'] / math.sqrt(curves[bits][y['ci']]['r']) for y in sm]
            vals.append(statistics.mean(vv) / math.sqrt(math.pi / (2 * m)))
        vals.sort()
        bm[m] = (statistics.mean([x['additions'] / x['m'] / math.sqrt(curves[bits][x['ci']]['r'])
                                  for x in rs if x['m'] == m]) / math.sqrt(math.pi / (2 * m)),
                 vals[49], vals[1949])
    # sqrt(m) slope: log-log regression of per-target normalized additions on m
    ms = [1, 2, 4, 8, 16, 32]
    xs = [math.log(m) for m in ms]
    ys = [math.log(per[m]['per']) for m in ms]
    xb = sum(xs) / len(xs); yb = sum(ys) / len(ys)
    slope = sum((a - xb) * (b - yb) for a, b in zip(xs, ys)) / sum((a - xb) ** 2 for a in xs)
    slopes[bits] = round(slope, 4)
    m32 = bm[32]
    summary['%s' % bits] = {
        'ratios': {m: round(bm[m][0], 4) for m in ms},
        'ratio_cis': {m: [round(bm[m][1], 4), round(bm[m][2], 4)] for m in ms},
        'm32_ratio': round(m32[0], 4),
        'm32_ci': [round(m32[1], 4), round(m32[2], 4)],
        'm32_within_115': m32[2] <= 1.15,
        'slope': round(slope, 4),
    }
    out['summary'] = summary
verdict = {
    'supports_bound': all(summary[b]['m32_within_115'] for b in ('30', '34')),
    'm32_ratio_30': summary['30']['m32_ratio'],
    'm32_ci_30': summary['30']['m32_ci'],
    'm32_ratio_34': summary['34']['m32_ratio'],
    'm32_ci_34': summary['34']['m32_ci'],
}
out['verdict'] = verdict
out['slopes'] = slopes
print('ECDLP_RESULT_JSON:' + json.dumps(out))
json.dump(out, open('verdict1796.json', 'w'), indent=1)

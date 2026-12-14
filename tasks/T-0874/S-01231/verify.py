import json, math, random
import simlib as S
d = json.load(open('results.json'))
rng = random.Random(7)
ratios = {}
for b, o, v in d['solves']:
    N = d['curves'][str(b)][3]
    ratios.setdefault(b, []).append(o / (math.sqrt(math.pi * N / 2) / math.sqrt(6)))
for b, (p, a, bb, N, P) in d['curves'].items():
    assert S.isprime(N) and S.isprime(p) and p % 12 == 7 and S.mul(N, tuple(P), p, a) is None
out = {'verified_all': all(v for _, _, v in d['solves']), 'n': len(d['solves'])}
sizes = sorted(ratios)
for b in sizes:
    r = ratios[b]; m = sum(r) / len(r)
    bs = sorted(sum(rng.choice(r) for _ in r) / len(r) for _ in range(500))
    out[str(b)] = [round(m, 2), round(bs[12], 2), round(bs[487], 2), len(r)]
xs = sizes; ys = [math.log2(sum(ratios[b]) / len(ratios[b])) for b in sizes]
mx, my = sum(xs) / 4, sum(ys) / 4
out['slope_log2_per_bit'] = round(sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sum((x-mx)**2 for x in xs), 3)
print(json.dumps(out))

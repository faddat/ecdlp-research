import json, math, random
import simlib as S
d = json.load(open('results.json'))
rng = random.Random(11)
def boot(xs, f, n=400):
    v = sorted(f([rng.choice(xs) for _ in xs]) for _ in range(n)); return v[10], v[389]
mean = lambda a: sum(a) / len(a)
out = {'verified': [sum(1 for s in d['solves'] if s[4]), len(d['solves'])], 'curves': []}
for cv in d['curves']:
    p, r, m = cv['p'], cv['r'], cv['m']
    assert S.isprime(r) and S.mul(r, tuple(cv['P']), p, 0) is None and cv['H'] == 6 * m
    g6 = [(s[2], s[3]) for s in d['solves'] if s[0] == p and s[1] == 'G6']
    h = [(s[2], s[3]) for s in d['solves'] if s[0] == p and s[1] == 'H']
    og, oh = [a for a, _ in g6], [a for a, _ in h]
    sg, sh = [b for _, b in g6], [b for _, b in h]
    ratio = lambda a, b: mean(a) / mean(b)
    # bootstrap of ops_H / ops_G6 by resampling each sample independently
    bs = sorted(mean([rng.choice(oh) for _ in oh]) / mean([rng.choice(og) for _ in og]) for _ in range(400))
    out['curves'].append({'p': p, 'r': r, 'H': cv['H'], 'm': m, 'n': [len(og), len(oh)],
        'ops_G6': round(mean(og)), 'ops_H': round(mean(oh)),
        'ops_H_over_G6': [round(ratio(oh, og), 2), round(bs[10], 2), round(bs[389], 2)],
        'predicted_ops_ratio_sqrt_m': round(math.sqrt(m), 2),
        'steps_gain_G6_over_H': round(ratio(sg, sh), 2), 'predicted_steps_gain_sqrt_m': round(math.sqrt(m), 2),
        'canon_overhead_ops_per_step_H': round(mean(oh) / mean(sh), 2)})
cs = out['curves']
print(json.dumps({'ok': out['verified'][0] == out['verified'][1] == 640, 'curves': len(cs),
  'min_ops_ratio_H_over_G6': min(c['ops_H_over_G6'][0] for c in cs),
  'max_ops_ratio_H_over_G6': max(c['ops_H_over_G6'][0] for c in cs),
  'all_ci_lower_gt_1': all(c['ops_H_over_G6'][1] > 1 for c in cs)}))
open('detail.json','w').write(json.dumps(out))

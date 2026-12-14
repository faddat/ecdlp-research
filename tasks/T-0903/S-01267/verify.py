import json, math, random
import simlib as S
d = json.load(open('results.json'))
for b, c in d['curves'].items():
    assert S.isprime(c['N']) and S.mul(c['N'], tuple(c['P']), c['p'], c['a']) is None
rng = random.Random(5)
bad = 0; tot = 0; rows = []
for cell in d['cells']:
    c = d['curves'][str(cell['bits'])]
    for n, qx, qy in cell['certs']:
        tot += 1
        if S.mul(n, tuple(c['P']), c['p'], c['a']) != (qx, qy): bad += 1
    x = cell['calls']; eps = cell['eps']; k = len(x)
    mean = sum(x) / k
    bs = sorted(sum(rng.choice(x) for _ in x) / k for _ in range(300))
    ci = (bs[7], bs[292])
    sd_th = math.sqrt((1 - eps)) / eps
    tail = {str(t): [round(sum(1 for v in x if v > t) / k, 3), round((1 - eps) ** t, 3)] for t in (1, int(1 / eps), int(3 / eps))}
    rows.append({'bits': cell['bits'], 'eps': eps, 'solves': k, 'mean': round(mean, 2), 'ci95': [round(ci[0], 2), round(ci[1], 2)],
                 'inv_eps': 1 / eps, 'inside': ci[0] <= 1 / eps <= ci[1], 'z': round((mean - 1 / eps) / (sd_th / math.sqrt(k)), 2), 'tail_emp_vs_theory': tail})
open('table.json', 'w').write(json.dumps(rows))
print(json.dumps({'ok': bad == 0 and tot > 0, 'certs': tot, 'cells': len(rows), 'min_solves_per_cell': min(r['solves'] for r in rows),
                  'cells_with_abs_z_le_1.96': sum(abs(r['z']) <= 1.96 for r in rows), 'max_abs_z': max(abs(r['z']) for r in rows)}))

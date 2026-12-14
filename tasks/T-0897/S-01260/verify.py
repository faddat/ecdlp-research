import json, math
import simlib as S
d = json.load(open('results.json'))
for b, c in d['curves'].items():
    assert S.isprime(c['N']) and S.mul(c['N'], tuple(c['P']), c['p'], c['a']) is None
rows = []
for r in d['cells']:
    m, n = r['m'], r['steps']; t4 = r['cycles'].get('4', 0)
    rate = t4 / n
    pred = (m - 1) / (4 * m ** 3)
    se = math.sqrt(max(t4, 1)) / n
    rows.append({'bits': r['bits'], 'm': m, 'steps': n, 'traps4': t4, 'rate': rate, 'pred': pred,
                 'c_hat': rate * m * m, 'rel_err': rate / pred - 1, 'z': (rate - pred) / se})
out = {'solves_verified': d['solves_verified'], 'cells': len(rows),
       'mean_c_hat_by_m': {str(m): round(sum(x['c_hat'] for x in rows if x['m'] == m) / 3, 3) for m in (8, 16, 32, 64)},
       'max_abs_rel_err': round(max(abs(x['rel_err']) for x in rows), 2),
       'c_hat_range': [round(min(x['c_hat'] for x in rows), 3), round(max(x['c_hat'] for x in rows), 3)]}
open('table.json', 'w').write(json.dumps(rows))
print(json.dumps(out))

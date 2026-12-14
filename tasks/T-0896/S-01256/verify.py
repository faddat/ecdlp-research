import json, math, time
import psiwalk
from analyze import analyze
t0 = time.time()
res = json.load(open("results.json"))
cnt = 0
for c in res:
    P = tuple(c['P']); p = c['p']
    assert psiwalk.mul(c['r'], P, p) is None and psiwalk.isp(c['r'])
    assert (c['lam'] ** 2 + c['lam'] + 1) % c['r'] == 0 and c['mu'] == (1 + 2 * c['lam']) % c['r']
    assert psiwalk.mul(c['lam'], P, p) == (c['beta'] * P[0] % p, P[1])
    assert pow(c['mu'], c['ordmu'], c['r']) == 1 and c['ordmu'] < 1000
    for var in ("G6", "H"):
        for n, nn, ops, st, walks in c['rows'][var]:
            assert nn == n and psiwalk.mul(nn, P, p) == psiwalk.mul(n, P, p); cnt += 1
# replay first 3 solves of curves 0 and 5 and compare to stored op counts
for ci in (0, 5):
    c = res[ci]
    for k in range(3):
        for var in ("G6", "H"):
            n = c['rows'][var][k][0]
            o = psiwalk.solve(dict(c), var, 7 * k + ci, n)
            assert o[0] == c['rows'][var][k][2] and o[3] == n, (ci, k, var)
a = analyze(res)
# structural claim: gain sqrt(|H|/6) <= sqrt(ordmu) < ordmu, so predicted net ratio ordmu/sqrt(|H|/6) > 1 for every curve
assert all(x['pred_ratio_net'] > 1 and x['ci_ratio'][0] > 1 for x in a)
print(json.dumps({"ok": True, "verified": cnt, "curves": len(res), "min_ratio_ci_low": round(min(x['ci_ratio'][0] for x in a), 2)}))

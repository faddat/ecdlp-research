#!/usr/bin/env python3
# Verifier for T-0980 (stdlib only): certifies curves, checks [n]P==Q, recomputes quantiles / KS / CIs from raw results.
import base64, json, math, os, random, sys, time, zlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import analyze
t0 = time.time()
def isp(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1] + Q[1]) % p == 0: return None
        l = (3 * P[0] * P[0] + a) * pow(2 * P[1], -1, p) % p
    else: l = (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
    x = (l * l - P[0] - Q[0]) % p; return (x, (l * (P[0] - x) - P[1]) % p)
def mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add(R, P, a, p)
        P = add(P, P, a, p); k >>= 1
    return R
curves = json.load(open(os.path.join(HERE, "curves4.json")))
for c in curves:
    p, a, b, r, P = c['p'], c['a'], c['b'], c['r'], tuple(c['P'])
    assert 28 <= p.bit_length() <= 40 and isp(p) and isp(r) and a % p and b % p and (4 * a ** 3 + 27 * b * b) % p
    assert (P[1] ** 2 - P[0] ** 3 - a * P[0] - b) % p == 0 and mul(r, P, a, p) is None and abs(r - p - 1) <= 2 * math.isqrt(p) + 2
print("curves certified:", len(curves))
rows = json.loads(zlib.decompress(base64.b64decode(open(os.path.join(HERE, "results.z64"), "rb").read())))["rows"]
assert all(r[4] == r[5] for r in rows if r[9] == 1)                       # found n equals planted n
rng = random.Random(8)
for rw in rng.sample([r for r in rows if r[9] == 1], 300):
    c = curves[rw[1]]; P = tuple(c['P']); assert mul(rw[5], P, c['a'], c['p']) == mul(rw[4], P, c['a'], c['p'])
cs = analyze.cells(rows, curves)
assert len(cs) == 12 and all(len(v) >= 400 for v in cs.values())
st = json.load(open(os.path.join(HERE, "analysis.json")))
for key, rs in sorted(cs.items()):
    new = analyze.cell_stats(rs, curves[key[1]], key[0], 0)
    old = st['cells']["%d_%d" % key]
    for f in ('ks0', 'ks1', 'q0.5', 'q0.9', 'q0.99', 'mean', 'm1_0.5', 'm1_0.9', 'm1_0.99'): assert abs(new[f] - old[f]) < 1e-9, (key, f)
    for f in ('ci0.5', 'ci0.9', 'ci0.99'): assert new[f] == old[f]
    for f in ('0.5', '0.9', '0.99'):                                          # stored bootstrap CI contains the point estimate
        assert old['bci' + f][0] <= old['q' + f] <= old['bci' + f][1]
for cfg in analyze.CFGS:
    new = analyze.pooled(rows, curves, cfg); old = st['pooled'][str(cfg)]
    for f in ('ks0', 'ks1', 'q0.5', 'q0.9', 'q0.99'): assert abs(new[f] - old[f]) < 1e-9
# fresh bootstrap (200 resamples) on one pooled-sized cell as a sanity check of stored CIs
rs = cs[(0, 3)]; v = sorted(r[6] / math.sqrt(curves[3]['r']) for r in rs if r[9] == 1)
lo, hi = analyze.boot_q(v, len(rs), 0.9, 200, random.Random(1)); o = st['cells']['0_3']['bci0.9']
assert lo < o[1] and hi > o[0]
print("quantiles, KS, order-statistic CIs recomputed; %d solves; %.1fs" % (len(rows), time.time() - t0))
assert time.time() - t0 < 60; print("VERIFY OK")

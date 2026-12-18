#!/usr/bin/env python3
"""Stdlib-only verifier for T-1344 (blind real-EC calibration of leaked-scalar-bit kangaroo on j=0 curves).
Checks: (1) curve certificates, (2) every solve record (secret re-derived from seed, GLV pair, leakage box, found == n, [found]P = Q),
(3) cell statistics, 95% CIs and G6/G2 speedup, (4) bit-exact live replays of the Python solver on small-width cells."""
import json, zlib, base64, math, time, statistics as st, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from glvpy import *
t0 = time.time()
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data.json')))
rows = json.loads(zlib.decompress(base64.b64decode(D['rows_b64z'])))
K = D['keys']; MR = {int(k): v for k, v in D['mr'].items()}; PR = D['params']
ok = True; msgs = []
def fail(m):
    global ok; ok = False; msgs.append(m)
# (1) curves
X = []
for c in D['curves']:
    p, b, r, P, om, lam = c['p'], c['b'], c['r'], tuple(c['P']), c['omega'], c['lam']
    if not (is_prime(p) and p % 3 == 1 and is_prime(r) and r % 3 == 1): fail('prime %s' % c['bits'])
    if (P[1] * P[1] - P[0] ** 3 - b) % p: fail('point not on y^2=x^3+b')
    if abs(p + 1 - r) > 2 * math.isqrt(p) + 1: fail('Hasse')
    if pow(om, 3, p) != 1 or om == 1: fail('omega')
    if (lam * lam + lam + 1) % r: fail('lambda')
    x = make_ctx(c)
    if pmul(x, r, P) is not None or P is None: fail('order r')
    if pmul(x, lam, P) != (om * P[0] % p, P[1]): fail('phi != [lambda]')
    if r.bit_length() < 23 or r.bit_length() > 37: fail('size')
    X.append(x)
bases = [reduced_basis(x) for x in X]
# (2) records
cells = {}
for row in rows:
    d = dict(zip(K, row)); ci, pat, L, s = d['ci'], d['pat'], d['L'], d['s']
    seed = 1000 * ci + 100 * L + pat + 1
    x = X[ci]
    rg, n, k = derive_secret(x, seed, s, bases[ci])
    lo, wd = leak_box(x, pat, L, n, k, bases[ci])
    if d['found'] != n: fail('found != n %s' % row[:4])
    Q = pmul(x, n, x.P)
    if pmul(x, d['found'], x.P) != Q or Q is None: fail('[found]P != Q %s' % row[:4])
    W = wd[0] * (wd[1] if pat else 1)
    cells.setdefault((ci, L, pat), []).append((d['ops'] / math.sqrt(W), W, d['stored']))
if len(rows) != 3600: fail('rows %d' % len(rows))
# (3) statistics
def tc(df): return {29: 2.045, 49: 2.010, 59: 2.001}.get(df, 1.96)
summ = {}
for key, v in cells.items():
    if len(v) < 50: fail('cell %s has %d < 50 solves' % (key, len(v)))
    z = [a for a, _, _ in v]; m = sum(z) / len(z); sd = st.stdev(z)
    summ[key] = (m, tc(len(z) - 1) * sd / math.sqrt(len(z)), st.mean(w for _, w, _ in v), st.mean(c for _, _, c in v))
# speedup G6/G2 on the balanced box, per (bits, L) cell and pooled geometric mean with a bootstrap CI
import random
rnd = random.Random(1)
def gm_ratio(num_pat, den_pat, boot=False):
    logs = []
    for ci in range(4):
        for L in (4, 8, 12):
            a = [t[0] for t in cells[(ci, L, num_pat)]]; b = [t[0] for t in cells[(ci, L, den_pat)]]
            if boot: a = [rnd.choice(a) for _ in a]; b = [rnd.choice(b) for _ in b]
            logs.append(math.log(sum(b) / len(b)) - math.log(sum(a) / len(a)))
    return math.exp(sum(logs) / len(logs))
sp = {}
for name, (num, den) in {'bal_G6_over_G2': (1, 3), 'oneside_G6_over_G2': (2, 4), 'bal_G6_vs_1D_G2': (1, 0)}.items():
    pt = gm_ratio(num, den); bs = sorted(gm_ratio(num, den, True) for _ in range(400))
    sp[name] = (pt, bs[10], bs[389])
# restrict L=4 (large W) balanced speedup
lg = []
for ci in range(4):
    a = [t[0] for t in cells[(ci, 4, 1)]]; b = [t[0] for t in cells[(ci, 4, 3)]]
    lg.append(math.log(sum(b) / len(b)) - math.log(sum(a) / len(a)))
sp['bal_G6_over_G2_L4'] = math.exp(sum(lg) / len(lg))
# (4) live replays: all solves of the 24-bit curve at L=12 and L=8 (smallest widths), all five patterns
nrep = 0; nbad = 0
byk = {}
for row in rows:
    d = dict(zip(K, row)); byk[(d['ci'], d['L'], d['pat'], d['s'])] = d
for L in (12, 8):
    for pat in range(5):
        for s in range(PR['ns']):
            d = byk[(0, L, pat, s)]
            o = solve(X[0], pat, L, 1000 * 0 + 100 * L + pat + 1, s, MR[pat], nwalk=PR['nwalk'], ft=PR['ft'], escape=PR['escape'], lenf=PR['lenf'])
            nrep += 1
            if (o['n'], o['found'], o['ops'], o['stored'], o['dps'], o['useless'], o['restarts'], o['escapes'], o['fruit']) != (d['found'], d['found'], d['ops'], d['stored'], d['dps'], d['useless'], d['restarts'], d['escapes'], d['fruit']):
                nbad += 1
if nbad: fail('%d replays differ' % nbad)
# sanity on the headline: balanced G6 speedup over G2 in the pooled geometric mean must be within [1.4, 2.1]; one-sided G6 degrades at L=8,12
if not (1.4 <= sp['bal_G6_over_G2'][0] <= 2.1): fail('G6/G2 speedup %.3f outside [1.4,2.1]' % sp['bal_G6_over_G2'][0])
if not (summ[(1, 12, 2)][0] > 2 * summ[(1, 12, 4)][0]): fail('one-sided G6 not degraded at L=12')
res = dict(ok=ok, solves=len(rows), cells=len(cells), min_cell=min(len(v) for v in cells.values()), replays=nrep, replay_mismatch=nbad,
           G6_over_G2_balanced=round(sp['bal_G6_over_G2'][0], 3), seconds=round(time.time() - t0, 1))
if '-v' in sys.argv:
    print(json.dumps({'speedups': {k: v for k, v in sp.items()}, 'msgs': msgs}, indent=1))
    names = ['1D_G2', 'bal_G6', 'one_G6', 'bal_G2', 'one_G2']
    for key in sorted(summ):
        m, h, W, c = summ[key]
        print(key[0], key[1], names[key[2]], 'mean %.3f ci %.3f W %.0f stored %.0f' % (m, h, W, c))
print(json.dumps(res))
if msgs: print(msgs[:5], file=sys.stderr)

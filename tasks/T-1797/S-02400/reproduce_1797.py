#!/usr/bin/env python3
"""Reproduce T-1797 (g07): N_5 enumeration + c_k analysis from packed raw records.
Prints one compact JSON line at the end."""
import json, zlib, base64, math, random

M64 = (1 << 64) - 1

# ---- exact N_k enumeration (interval-indecomposable pairings) ----
def pairings(items):
    items = list(items)
    if not items:
        yield []
        return
    first = items[0]
    for i in range(1, len(items)):
        partner = items[i]
        rest = [x for x in items[1:] if x != partner]
        for p in pairings(rest):
            yield [(first, partner)] + p

def indecomposable(n, pairing):
    partner = {}
    for a, b in pairing:
        partner[a] = b; partner[b] = a
    for length in range(2, n, 2):
        for start in range(1, n - length + 2):
            if all(start <= partner[x] <= start + length - 1 for x in range(start, start + length)):
                return False
    return True

N = {}
for k in range(1, 6):
    n = 2 * k
    N[k] = sum(1 for p in pairings(range(1, n + 1)) if indecomposable(n, p))
assert [N[1], N[2], N[3], N[4]] == [1, 1, 4, 27]

# ---- certify the instance curves ----
CUR = json.load(open('spec_curves.json'))
def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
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
def add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1]+Q[1]) % p == 0: return None
        l = (3*P[0]*P[0]+a)*pow(2*P[1], -1, p) % p
    else:
        l = (Q[1]-P[1])*pow(Q[0]-P[0], -1, p) % p
    x = (l*l-P[0]-Q[0]) % p
    return (x, (l*(P[0]-x)-P[1]) % p)
def mul(k, P, p):
    R = None
    while k:
        if k & 1: R = add(R, P, p)
        P = add(P, P, p); k >>= 1
    return R
for c in CUR:
    p, a, r, b, P = c[1], c[2], c[3], c[4], (c[5], c[6])
    assert isprime(p) and isprime(r) and (P[1]*P[1]-P[0]**3-a*P[0]-b) % p == 0
    assert mul(r, P, p) is None and r > 4*math.isqrt(p)+4

# ---- measurement records ----
D = json.loads(zlib.decompress(base64.b64decode(open('data1797.b64').read())).decode())
for k in D:
    D[k] = [D[k][str(c)] for c in sorted(D[k], key=int)]
B = 4000
rng = random.Random(20261219)
out = {'N': [N[k] for k in range(1, 6)], 'c5_pred': N[5] / 16, 'cells': {}}
odd = 0
for key, vals in sorted(D.items()):
    J = int(key.split('_')[0][1:])
    lag = int(key.split('_')[1][3:])
    k = lag // 2
    ev = sum(v[0] for v in vals); st = sum(v[1] for v in vals)
    pt = ev / st
    boots = []
    for _ in range(B):
        se = ss = 0
        for _i in range(len(vals)):
            e, s = vals[rng.randrange(len(vals))]
            se += e; ss += s
        boots.append(se / ss)
    boots.sort()
    ck = pt * 2 * J ** k
    out['cells']['J%d_lag%d' % (J, lag)] = {'events': ev, 'steps': st,
        'c_k': round(ck, 4), 'ci': [round(boots[int(0.025 * B)] * 2 * J ** k, 4),
                                    round(boots[int(0.975 * B)] * 2 * J ** k, 4)],
        'width': round((boots[int(0.975 * B)] - boots[int(0.025 * B)]) * 2 * J ** k, 4)}
    if lag % 2 == 1:
        odd += ev
out['odd_lag_events'] = odd
if 'J32_lag10' in out['cells'] and 'J64_lag10' in out['cells']:
    out['c5_finite_J_drift'] = round(out['cells']['J32_lag10']['c_k'] - out['cells']['J64_lag10']['c_k'], 4)
print(json.dumps(out, sort_keys=True, separators=(',', ':')))

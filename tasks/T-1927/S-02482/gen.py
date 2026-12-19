#!/usr/bin/env python3
"""T-1927 instances: 10 certified j=0 curves at 40 bits, 150 independent targets each.

The curves come from the T-1658 set (first 10 of curves40.json) and are re-certified here
from scratch: p prime of the right bit length, r prime, r^2 > 16p, b not 0, [r]P = O,
beta^3 = 1 mod p, lam^2 + lam + 1 = 0 mod r, and phi(P) = [lam]P where phi(x, y) = (beta*x, y).

Targets are derived from a published rule, so a verifier rebuilds every one of them without
trusting this file:  n(curve, k) = 1 + splitmix64(40*1000003 + curve*7919 + k*131071) % (r-1).
"""
import json, sys

M64 = (1 << 64) - 1
def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & M64
    z = x
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def add(Pt, Q, p):
    if Pt is None: return Q
    if Q is None: return Pt
    x1, y1 = Pt; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if Pt == Q: lam = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
    else:       lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def mul(k, Pt, p):
    R = None
    while k:
        if k & 1: R = add(R, Pt, p)
        Pt = add(Pt, Pt, p); k >>= 1
    return R

BITS, NCURVE, NTGT = 40, 10, 150
curves = json.load(open('curves40.json'))[:NCURVE]
out = []
for ci, c in enumerate(curves):
    p, b, r = c['p'], c['b'], c['r']
    beta, lam = c['beta'], c['lam']
    P = tuple(c['P'])
    assert is_prime(p) and p.bit_length() == BITS, (ci, 'p')
    assert is_prime(r), (ci, 'r')
    assert r * r > 16 * p, (ci, 'hasse')
    assert b % p != 0, (ci, 'singular')
    assert (P[1] * P[1] - P[0] ** 3 - b) % p == 0, (ci, 'P on curve')
    assert mul(r, P, p) is None, (ci, '[r]P = O')
    assert pow(beta, 3, p) == 1 and beta % p != 1, (ci, 'beta cube root')
    assert (lam * lam + lam + 1) % r == 0, (ci, 'lam')
    assert ((beta * P[0]) % p, P[1]) == mul(lam, P, p), (ci, 'phi(P) = [lam]P')
    for k in range(NTGT):
        n = 1 + splitmix64(BITS * 1000003 + ci * 7919 + k * 131071) % (r - 1)
        Q = mul(n, P, p)
        out.append({'curve': ci, 'tgt': k, 'p': p, 'b': b, 'r': r, 'beta': beta,
                    'lam': lam, 'Px': P[0], 'Py': P[1], 'Qx': Q[0], 'Qy': Q[1], 'n': n})
    print('curve %d certified, %d targets' % (ci, NTGT), flush=True)
json.dump({'bits': BITS, 'ncurve': NCURVE, 'ntgt': NTGT, 'instances': out},
          open('inst40.json', 'w'))
print('wrote %d instances' % len(out))

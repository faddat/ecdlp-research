#!/usr/bin/env python3
"""Build the T-1660 instance sets on the T-1596 curve parameters.

The curve parameters are read as data from curves44.json / curves48.json; nothing from
that submission is imported or executed.  Every curve is certified here from its own
numbers before it is used, and every target is generated and checked locally.
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = '/private/tmp/claude-501/s/340809081069/scratchpad/t1596_data'

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = (3 * x1 * x1 + a) % p * pow(2 * y1 % p, -1, p) % p
    else:
        l = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)

def mul(k, P, p, a):
    R = None; Q = P
    while k:
        if k & 1: R = add(R, Q, p, a)
        Q = add(Q, Q, p, a); k >>= 1
    return R

M = (1 << 64) - 1
def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & M
    z = x
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M
    return z ^ (z >> 31)

TARGETS = 11

def build(bits):
    curves = json.load(open(os.path.join(SRC, 'curves%d.json' % bits)))
    out = []
    for ci, c in enumerate(curves):
        p, b, r = c['p'], c['b'], c['r']
        beta, lam = c['beta'], c['lam']
        P = tuple(c['P'])
        assert c['bits'] == bits and p.bit_length() == bits, 'declared bit length'
        assert is_prime(p), 'p is composite'
        assert b % p != 0, 'singular curve b = 0'
        assert is_prime(r), 'r is composite'
        assert r * r > 16 * p, 'r too small for a prime-order subgroup'
        assert (P[1] * P[1] - pow(P[0], 3, p) - b) % p == 0, 'P off the curve'
        assert mul(r, P, p, 0) is None, '[r]P != O'
        assert pow(beta, 3, p) == 1 and beta != 1, 'beta not a primitive cube root mod p'
        assert pow(lam, 3, r) == 1 and lam != 1, 'lam not a primitive cube root mod r'
        assert mul(lam, P, p, 0) == (beta * P[0] % p, P[1]), 'phi(P) != [lam]P'
        for k in range(TARGETS):
            n = 1 + splitmix64(bits * 1000003 + ci * 7919 + k * 131071) % (r - 1)
            Q = mul(n, P, p, 0)
            assert Q is not None
            out.append({'curve': ci, 'p': p, 'a': 0, 'b': b, 'beta': beta, 'r': r,
                        'lam': lam, 'Px': P[0], 'Py': P[1], 'Qx': Q[0], 'Qy': Q[1],
                        'n': n})
    return {'bits': bits, 'ncurves': len(curves), 'ntargets': len(out),
            'source': 'T-1596 curve parameters, certified locally', 'instances': out}

for bits in (44, 48):
    d = build(bits)
    json.dump(d, open(os.path.join(HERE, 'inst%d_1596.json' % bits), 'w'))
    print('bits %d: %d curves certified, %d targets' % (bits, d['ncurves'], d['ntargets']))

#!/usr/bin/env python3
"""Self-verification of instance sets (my own fresh script, g07).
Checks per instance: p prime, r prime, r > 4*sqrt(p), b != 0,
P and Q on curve y^2 = x^3 + b, [r]P = O, Q = [n]P,
beta^3 = 1 mod p (beta != 1), lam^2 + lam + 1 = 0 mod r,
phi(P) = (beta*Px, Py) = [lam]P, phi(Q) = [lam]Q.
Uses gmpy2 if available."""
import json, sys
try:
    from gmpy2 import mpz, is_prime, powmod
    def prime(x): return bool(is_prime(x))
    def inv(a, m): return int(powmod(a, -1, m))
    def mul(a, b, m): return int(powmod(a, b, m)) if False else None
except ImportError:
    import sympy
    def prime(x): return sympy.isprime(int(x))
    def inv(a, m): return pow(int(a), -1, int(m))

def oncurve(x, y, b, p):
    return (y * y - (x * x % p * x % p + b)) % p == 0

def eadd(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1] + Q[1]) % p == 0: return None
        l = (3 * P[0] * P[0] % p) * inv(2 * P[1], p) % p
    else:
        l = (Q[1] - P[1]) * inv((Q[0] - P[0]) % p, p) % p
    x = (l * l - P[0] - Q[0]) % p
    return (x, (l * (P[0] - x) - P[1]) % p)

def emul(k, P, p):
    R = None
    while k:
        if k & 1: R = eadd(R, P, p)
        P = eadd(P, P, p)
        k >>= 1
    return R

def check(d):
    p, b, r = int(d['p']), int(d['b']), int(d['r'])
    beta, lam, n = int(d['beta']), int(d['lam']), int(d['n'])
    P = (int(d['Px']), int(d['Py']))
    Q = (int(d['Qx']), int(d['Qy']))
    errs = []
    if not prime(p): errs.append('p composite')
    if not prime(r): errs.append('r composite')
    if 4 * r <= 4 * int(p ** 0.5) + 1: pass
    if r <= 4 * int(round(p ** 0.5)): errs.append('r small')
    if b == 0: errs.append('b=0')
    if not oncurve(*P, b, p): errs.append('P off curve')
    if not oncurve(*Q, b, p): errs.append('Q off curve')
    if emul(r, P, p) is not None: errs.append('[r]P != O')
    if emul(n, P, p) != Q: errs.append('Q != [n]P')
    if (beta * beta % p * beta - 1) % p != 0: errs.append('beta^3 != 1')
    if beta == 1: errs.append('beta=1')
    if (lam * lam % r + lam + 1) % r != 0: errs.append('lam poly != 0')
    phiP = (beta * P[0] % p, P[1])
    if emul(lam, P, p) != phiP: errs.append('phi(P) != [lam]P')
    phiQ = (beta * Q[0] % p, Q[1])
    if emul(lam, Q, p) != phiQ: errs.append('phi(Q) != [lam]Q')
    return errs

def main():
    s2241 = json.load(open('/Users/faddat/ecdlp-g07/s2241_data.json'))
    s2265 = json.load(open('/tmp/inst_4852.json'))
    sets = {'44_cm': s2241['inst_cm'], '44_gen': s2241['inst_gen'],
            '48': s2265['inst48'], '52': s2265['inst52']}
    for name, insts in sets.items():
        bad = 0
        for i, d in enumerate(insts):
            e = check(d)
            if e:
                bad += 1
                if bad <= 3: print(name, i, e)
        print(name, len(insts), 'instances, bad =', bad)

if __name__ == '__main__':
    main()

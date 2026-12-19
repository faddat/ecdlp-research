#!/usr/bin/env python3
"""Check g6.c against ref_g6.py for the order-6 class walk (A = 6), which needs a j = 0
curve.  The automorphism itself is certified here, so the arm cannot be run on a curve
that does not carry it."""
import json, subprocess, os, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('ref', os.path.join(HERE, 'ref_g6.py'))
ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)
INST = json.load(open(os.path.join(HERE, 'inst30_j0.json')))['instances']

def add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3 * x1 * x1 + a) % p * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def mul(k, P, p, a):
    R = None; Q = P
    while k:
        if k & 1: R = add(R, Q, p, a)
        Q = add(Q, Q, p, a); k >>= 1
    return R

# certify the order-6 structure on every instance before a single walk is run
for d in INST:
    p, b, r, beta, lam = d['p'], d['b'], d['r'], d['beta'], d['lam']
    P = (d['Px'], d['Py'])
    assert pow(beta, 3, p) == 1 and beta != 1, 'beta is not a primitive cube root mod p'
    assert pow(lam, 3, r) == 1 and lam != 1, 'lam is not a primitive cube root mod r'
    assert (P[1] * P[1] - P[0] ** 3 - b) % p == 0, 'P off the j = 0 curve'
    assert mul(lam, P, p, 0) == (beta * P[0] % p, P[1]), 'phi(P) != [lam]P'
    assert mul(r, P, p, 0) is None, '[r]P != O'
print('order-6 structure certified on %d instances' % len(INST))

CFG = [(6, e, J, DB, escw) for e in (0, 1, 2)
       for (J, DB, escw) in ((256, 6, 4), (256, 8, 4), (64, 6, 2), (64, 6, 16),
                             (16, 4, 4), (1024, 8, 4))]
bad = 0; n = 0; unsolved = 0
for (A, emode, J, DB, escw) in CFG:
    for ii, d in enumerate(INST[:3]):
        seed = (ii * 1000003 + 30 * 61) & 0xFFFFFFFF
        cmd = [os.path.join(HERE, 'g6'), str(A), str(emode), str(d['p']), '0',
               str(d['b']), str(d['beta']), str(d['r']), str(d['lam']), str(d['Px']),
               str(d['Py']), str(d['Qx']), str(d['Qy']), str(J), str(DB), '40',
               str(escw), str(seed), '4000000']
        got = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
        exp = [str(v) for v in ref.run(A, emode, d['p'], 0, d['b'], d['beta'], d['r'],
                                       d['lam'], d['Px'], d['Py'], d['Qx'], d['Qy'], J,
                                       DB, 40, escw, seed, 4000000)]
        n += 1
        if got != exp:
            bad += 1
            print('MISMATCH A=%d emode=%d J=%d DB=%d escw=%d inst=%d' % (A, emode, J, DB, escw, ii))
            for k, (x, y) in enumerate(zip(got, exp)):
                if x != y: print('   field %d: c=%s ref=%s' % (k, x, y))
        elif got[0] != '1' or int(got[1]) % d['r'] != d['n'] % d['r']:
            unsolved += 1
            print('UNSOLVED A=%d emode=%d J=%d DB=%d inst=%d -> %s' % (A, emode, J, DB, ii, got[:2]))
print('configs compared: %d   MISMATCHES: %d   UNSOLVED: %d' % (n, bad, unsolved))

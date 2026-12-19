#!/usr/bin/env python3
"""Check g6.c against ref_g6.py for the order-6 class walk at the sizes this grid runs.

A solve at 40 to 48 bits is far beyond what the Python reference can do, so both
implementations are capped at the same small number of additions and compared on the
censored state: all 40 output fields, including the cycle-detection histograms and the
scalar pair carried at the cap.  The order-6 structure is certified on every instance
before a single step is taken."""
import json, subprocess, os, importlib.util, math
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('ref', os.path.join(HERE, 'ref_g6.py'))
ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)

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

MAXADDS = 200000
bad = 0; n = 0; certified = 0
for bits in (40, 44, 48):
    curves = json.load(open(os.path.join(HERE, 'curves%d.json' % bits)))
    INST = []
    for ci, c in enumerate(curves):
        for nn in c['ns']:
            Q = mul(nn, tuple(c['P']), c['p'], 0)
            INST.append({'p': c['p'], 'b': c['b'], 'r': c['r'], 'beta': c['beta'],
                         'lam': c['lam'], 'Px': c['P'][0], 'Py': c['P'][1],
                         'Qx': Q[0], 'Qy': Q[1], 'n': nn})
    for ii in (0, 11, 22):
        d = INST[ii]
        p, b, r, beta, lam = d['p'], d['b'], d['r'], d['beta'], d['lam']
        P = (d['Px'], d['Py'])
        assert pow(beta, 3, p) == 1 and beta != 1, 'beta'
        assert (lam * lam + lam + 1) % r == 0, 'lam not a root of x^2+x+1 mod r'
        assert mul(lam, P, p, 0) == (beta * P[0] % p, P[1]), 'phi(P) != [lam]P'
        assert mul(r, P, p, 0) is None, '[r]P != O'
        assert mul(d['n'], P, p, 0) == (d['Qx'], d['Qy']), '[n]P != Q'
        certified += 1
        for c0 in (800, 3200, 6400):
            DB = round(math.log2(math.sqrt(r / 6) / c0))
            for emode in (2, 1):
                seed = (ii * 1000003 + bits * 61) & 0xFFFFFFFF
                cmd = [os.path.join(HERE, 'g6'), '6', str(emode), str(p), '0', str(b),
                       str(beta), str(r), str(lam), str(P[0]), str(P[1]), str(d['Qx']),
                       str(d['Qy']), '256', str(DB), '8', '4', str(seed), str(MAXADDS)]
                got = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
                exp = [str(v) for v in ref.run(6, emode, p, 0, b, beta, r, lam, P[0],
                                               P[1], d['Qx'], d['Qy'], 256, DB, 8, 4,
                                               seed, MAXADDS)]
                n += 1
                if got != exp:
                    bad += 1
                    print('MISMATCH bits=%d c0=%d DB=%d emode=%d inst=%d'
                          % (bits, c0, DB, emode, ii))
                    for k, (x, y) in enumerate(zip(got, exp)):
                        if x != y: print('   field %d: c=%s ref=%s' % (k, x, y))
print('instances certified: %d   configs compared: %d   MISMATCHES: %d' % (certified, n, bad))

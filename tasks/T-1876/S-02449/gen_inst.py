#!/usr/bin/env python3
"""Certified general curves of prime order with targets, in the layout the driver expects."""
import importlib.util, json, os, random, sys
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('gg', os.path.join(HERE, 'gen_gen.py'))
gg = importlib.util.module_from_spec(spec); spec.loader.exec_module(gg)
bits = int(sys.argv[1]); ncurves = int(sys.argv[2]); ntgt = int(sys.argv[3]); seed = int(sys.argv[4])
cs, tried = gg.find(bits, ncurves, seed)
rng = random.Random(seed * 7919 + bits)
inst = []
for ci, c in enumerate(cs):
    p, a, b, r, Px, Py = c['p'], c['a'], c['b'], c['r'], c['Px'], c['Py']
    P = (Px, Py)
    assert gg.is_prime(p) and gg.is_prime(r)
    assert (4 * a * a % p * a + 27 * b * b) % p != 0
    assert (Py * Py - Px ** 3 - a * Px - b) % p == 0
    assert gg.ec_mul(r, P, p, a) is None and r > 4 * gg.isqrt(p)
    for _ in range(ntgt):
        n = rng.randrange(1, r); Q = gg.ec_mul(n, P, p, a)
        inst.append({'curve': ci, 'p': p, 'a': a, 'b': b, 'r': r,
                     'Px': Px, 'Py': Py, 'Qx': Q[0], 'Qy': Q[1], 'n': n})
print(json.dumps({'bits': bits, 'ncurves': len(cs), 'ntargets': ntgt, 'tried': tried,
                  'instances': inst}))

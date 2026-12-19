#!/usr/bin/env python3
"""Check br.c against ref_br.py on every output field."""
import json, subprocess, os, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod
gg = load('gen_gen'); ref = load('ref_br')
curves = json.load(open(os.path.join(HERE, 'curves24.json')))['curves']
CFG = [(1,64,6,0),(2,64,6,0),(4,64,6,0),(3,64,6,0),
       (1,64,6,1),(2,64,6,1),(4,64,6,1),
       (1,64,6,2),(2,64,6,2),(4,64,6,2),
       (2,16,4,0),(2,16,4,1),(2,16,4,2),
       (5,256,8,0),(5,256,8,1),(5,256,8,2)]
bad = 0; n = 0
for (m, J, DB, variant) in CFG:
    for ci in (0, 1):
        d = curves[ci]
        p, a, b, r, Px, Py = d['p'], d['a'], d['b'], d['r'], d['Px'], d['Py']
        ns = [(ci * 104729 + i * 7919 + 13 * m) % (r - 1) + 1 for i in range(m)]
        Qs = [gg.ec_mul(x, (Px, Py), p, a) for x in ns]
        seed = 1000003 * (m + 1) + 61 * ci + variant
        args = ['./br', str(p), str(a), str(b), str(r), str(Px), str(Py), str(m), str(J),
                str(DB), str(variant), str(seed), '200000']
        for q in Qs: args += [str(q[0]), str(q[1])]
        got = subprocess.run(args, capture_output=True, text=True,
                             cwd=HERE).stdout.split()
        exp = ref.run(p, a, b, r, Px, Py, m, J, DB, variant, seed, 200000, Qs)
        exp = [str(v) for v in exp]
        n += 1
        if got != exp:
            bad += 1
            print('MISMATCH m=%d J=%d DB=%d v=%d curve=%d' % (m, J, DB, variant, ci))
            for k, (x, y) in enumerate(zip(got, exp)):
                if x != y: print('   field %d: c=%s ref=%s' % (k, x, y))
            if len(got) != len(exp): print('   lengths', len(got), len(exp))
        else:
            if got[0] != '1' or [int(v) for v in got[8:8+m]] != ns:
                print('UNSOLVED or WRONG m=%d v=%d curve=%d -> %s' % (m, variant, ci, got[:5]))
print('configs compared: %d   MISMATCHES: %d' % (n, bad))

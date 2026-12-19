#!/usr/bin/env python3
"""Check g6.c against ref_g6.py on all 40 output fields, with a != 0 curves, A = 2 and the
new deterministic escape mode."""
import json, subprocess, os, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('ref', os.path.join(HERE, 'ref_g6.py'))
ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)
INST = json.load(open(os.path.join(HERE, 'inst30.json')))['instances']
# A = 6 needs a j = 0 curve with a genuine cube root of unity; these curves have a != 0,
# so the order-6 class walk is not defined on them and is checked separately in xcheck6.py.
CFG = [(2, e, 256, DB, 4) for e in (0, 1, 2) for DB in (6, 8, 10)] + \
      [(2, e, 16, 4, 4) for e in (0, 1, 2)] + \
      [(2, e, 64, 6, 2) for e in (0, 1, 2)] + \
      [(2, e, 64, 6, 16) for e in (0, 1, 2)] + \
      [(2, e, 1024, 8, 4) for e in (0, 1, 2)] + \
      [(2, e, 256, 12, 8) for e in (0, 1, 2)]
bad = 0; n = 0
for (A, emode, J, DB, escw) in CFG:
    for ii, d in enumerate(INST[:2]):
        seed = (ii * 1000003 + 30 * 61) & 0xFFFFFFFF
        cmd = [os.path.join(HERE, 'g6'), str(A), str(emode), str(d['p']), str(d['a']),
               str(d['b']), '0', str(d['r']), '0', str(d['Px']), str(d['Py']),
               str(d['Qx']), str(d['Qy']), str(J), str(DB), '40', str(escw), str(seed),
               '2000000']
        got = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
        exp = [str(v) for v in ref.run(A, emode, d['p'], d['a'], d['b'], 0, d['r'], 0,
                                       d['Px'], d['Py'], d['Qx'], d['Qy'], J, DB, 40,
                                       escw, seed, 2000000)]
        n += 1
        if got != exp:
            bad += 1
            print('MISMATCH A=%d emode=%d J=%d DB=%d escw=%d inst=%d' % (A, emode, J, DB, escw, ii))
            for k, (x, y) in enumerate(zip(got, exp)):
                if x != y: print('   field %d: c=%s ref=%s' % (k, x, y))
        elif got[0] != '1' or int(got[1]) != d['n']:
            print('UNSOLVED A=%d emode=%d J=%d DB=%d inst=%d -> %s' % (A, emode, J, DB, ii, got[:2]))
print('configs compared: %d   MISMATCHES: %d' % (n, bad))

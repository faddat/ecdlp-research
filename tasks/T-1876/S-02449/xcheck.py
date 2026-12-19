#!/usr/bin/env python3
"""Check g6.c against ref_g6.py on all 40 output fields, over every number of independent
jump tables this grid uses and both escape rules.  The two implementations build their
tables from the same second random stream, so a disagreement in the table construction
would show up as a disagreement in the very first step."""
import json, subprocess, os, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('ref', os.path.join(HERE, 'ref_g6.py'))
ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)
INST = json.load(open(os.path.join(HERE, 'inst30.json')))['instances']
CFG = [(em, J, DB, mt) for em in (2, 1) for mt in (1, 2, 4, 8, 16)
       for (J, DB) in ((256, 6), (256, 8), (64, 4))]
bad = 0; n = 0
for (emode, J, DB, mt) in CFG:
    for ii, d in enumerate(INST[:2]):
        seed = (ii * 1000003 + 30 * 61) & 0xFFFFFFFF
        cmd = [os.path.join(HERE, 'g6'), '2', str(emode), str(d['p']), str(d['a']),
               str(d['b']), '0', str(d['r']), '0', str(d['Px']), str(d['Py']),
               str(d['Qx']), str(d['Qy']), str(J), str(DB), '40', '4', str(seed),
               '1500000', str(mt)]
        got = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
        exp = [str(v) for v in ref.run(2, emode, d['p'], d['a'], d['b'], 0, d['r'], 0,
                                       d['Px'], d['Py'], d['Qx'], d['Qy'], J, DB, 40, 4,
                                       seed, 1500000, mt)]
        n += 1
        if got != exp:
            bad += 1
            print('MISMATCH emode=%d J=%d DB=%d mtab=%d inst=%d' % (emode, J, DB, mt, ii))
            for k, (x, y) in enumerate(zip(got, exp)):
                if x != y: print('   field %d: c=%s ref=%s' % (k, x, y))
print('configs compared: %d   MISMATCHES: %d' % (n, bad))

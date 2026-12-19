#!/usr/bin/env python3
"""Check g6.c against ref_g6.py at the sizes the grid actually runs, 44 and 48 bits.

Sessions at these sizes need tens of millions of additions to solve, which the Python
reference cannot do, so both implementations are capped at the same small number of
additions and compared on the censored state: every counter, every cycle-detection
histogram and the scalar pair carried at the cap.  That checks the bookkeeping at the
real sizes without needing a solve."""
import json, subprocess, os, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('ref', os.path.join(HERE, 'ref_g6.py'))
ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)
MAXADDS = 300000
CFG = [(2, e, 256, DB, 4) for e in (0, 1, 2) for DB in (8, 10, 12)]
bad = 0; n = 0
for bits in (44, 48):
    INST = json.load(open(os.path.join(HERE, 'inst%d_1596.json' % bits)))['instances']
    for (A, emode, J, DB, escw) in CFG:
        for ii in (0, 11):
            d = INST[ii]
            seed = (ii * 1000003 + bits * 61) & 0xFFFFFFFF
            cmd = [os.path.join(HERE, 'g6'), str(A), str(emode), str(d['p']), str(d['a']),
                   str(d['b']), str(d['beta']), str(d['r']), str(d['lam']), str(d['Px']),
                   str(d['Py']), str(d['Qx']), str(d['Qy']), str(J), str(DB), '40',
                   str(escw), str(seed), str(MAXADDS)]
            got = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
            exp = [str(v) for v in ref.run(A, emode, d['p'], d['a'], d['b'], d['beta'],
                                           d['r'], d['lam'], d['Px'], d['Py'], d['Qx'],
                                           d['Qy'], J, DB, 40, escw, seed, MAXADDS)]
            n += 1
            if got != exp:
                bad += 1
                print('MISMATCH bits=%d emode=%d DB=%d inst=%d' % (bits, emode, DB, ii))
                for k, (x, y) in enumerate(zip(got, exp)):
                    if x != y: print('   field %d: c=%s ref=%s' % (k, x, y))
print('configs compared: %d   MISMATCHES: %d' % (n, bad))

#!/usr/bin/env python3
"""Cross-check the C engine against the independent Python reference, with emphasis on the new
argument: jseed seeds the jump table only, so a table can be shared across instances while
walker starts stay independent.  Both sides are capped at the same small maxadds and the whole
censored state is compared field by field.

The decisive configurations are the pairs (seed=S1, jseed=Z) and (seed=S2, jseed=Z): if the
engine and the reference agree on both, and the reference builds its table from jseed alone,
then the table really is shared while the starts really differ.
"""
import json, subprocess, sys, importlib.util
spec = importlib.util.spec_from_file_location('ref', '/private/tmp/claude-501/s/340809081069/scratchpad/t1927/ref_g6.py')
ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)

inst = json.load(open('inst40.json'))['instances']
PICK = [inst[0], inst[1], inst[150], inst[300]]          # two curves, several targets
MAXADDS = 150000
A, CAPM = 6, 8
bad = 0; n = 0
for d in PICK:
    # certify the order-6 structure before stepping, as in T-1658
    assert pow(d['beta'], 3, d['p']) == 1
    assert (d['lam'] ** 2 + d['lam'] + 1) % d['r'] == 0
    for emode in (2, 1):
        for J, DB in ((256, 7), (256, 11), (64, 5)):
            for escw in (4,):
                for seed, jseed in ((12345, 999), (67890, 999), (12345, 4242), (7, 7)):
                    cmd = ['./g6', str(A), str(emode), str(d['p']), '0', str(d['b']),
                           str(d['beta']), str(d['r']), str(d['lam']), str(d['Px']), str(d['Py']),
                           str(d['Qx']), str(d['Qy']), str(J), str(DB), str(CAPM), str(escw),
                           str(seed), str(MAXADDS), '1', str(jseed)]
                    got = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
                    exp = ref.run(A, emode, d['p'], 0, d['b'], d['beta'], d['r'], d['lam'],
                                  d['Px'], d['Py'], d['Qx'], d['Qy'], J, DB, CAPM, escw,
                                  seed, MAXADDS, mtab=1, jseed=jseed)
                    exp = [str(v) for v in exp]
                    n += 1
                    if got != exp:
                        bad += 1
                        print('MISMATCH emode=%d J=%d DB=%d seed=%d jseed=%d' % (emode, J, DB, seed, jseed))
                        for k, (g, e) in enumerate(zip(got, exp)):
                            if g != e: print('   field %d: engine %s reference %s' % (k, g, e))
print(json.dumps({'configs': n, 'mismatches': bad}))
sys.exit(1 if bad else 0)

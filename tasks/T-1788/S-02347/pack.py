#!/usr/bin/env python3
"""Pack runs.tsv and the certified curves into one blob for the submission, column-major as
integers so that the repeated small columns compress."""
import base64, json, os, zlib
HERE = os.path.dirname(os.path.abspath(__file__))
rows = []
for line in open(os.path.join(HERE, 'runs.tsv')):
    t = line.split()
    if len(t) != 16: continue
    v = [int(x) for x in t]
    # the hits column equals rels by construction and is dropped; the scalar checksum is
    # folded to 16 bits, which still makes a wrong row pass with probability 2^-16
    rows.append(v[:7] + [v[7] & 0xFFFF] + v[8:14] + [v[15]])
rows.sort()
cols = [list(c) for c in zip(*rows)]
curves = {}
for bits in (24, 28, 32):
    cs = json.load(open(os.path.join(HERE, 'curves%d.json' % bits)))['curves']
    curves[bits] = [[c['p'], c['a'], c['b'], c['r'], c['Px'], c['Py']] for c in cs]
raw = json.dumps({'cols': cols, 'curves': curves}, separators=(',', ':')).encode()
b = base64.b64encode(zlib.compress(raw, 9)).decode()
json.dump({'rows': len(rows), 'data.b64': b},
          open(os.path.join(HERE, 'data.json'), 'w'), separators=(',', ':'))
print('rows', len(rows), 'raw', len(raw), 'b64', len(b),
      'file', os.path.getsize(os.path.join(HERE, 'data.json')))

#!/usr/bin/env python3
"""Pack runs.tsv and the instance sets into one blob for the submission.
Columns are stored column-major as integers, and the instance sets per curve rather than
per target, since the generator repeats every curve field across its seven targets."""
import base64, json, os, zlib
HERE = os.path.dirname(os.path.abspath(__file__))
KEEP = [0,1,2,3,4,5,6,7,8,9,10,11,12,13,15,17,18]   # see verify.py for the row layout
rows = []
for line in open(os.path.join(HERE,'runs.tsv')):
    t = line.split()
    if len(t) == 50: rows.append([int(t[k]) for k in KEEP])
cols = [list(c) for c in zip(*rows)]
inst = {}
for bits in (32,36,40,44):
    lst = json.load(open(os.path.join(HERE,'inst%d.json'%bits)))['instances']
    curves = {}; order = []
    for d in lst:
        key = d['curve']
        if key not in curves:
            curves[key] = [d['p'], d['b'], d['beta'], d['r'], d['lam'], d['Px'], d['Py']]
            order.append(key)
    inst[bits] = {'curves': [curves[k] for k in order],
                  'targets': [[d['curve'], d['Qx'], d['Qy'], d['n']] for d in lst]}
payload = {'keep': KEEP, 'cols': cols, 'inst': inst}
raw = json.dumps(payload, separators=(',',':')).encode()
b = base64.b64encode(zlib.compress(raw, 9)).decode()
json.dump({'rows': len(rows), 'data.b64': b},
          open(os.path.join(HERE,'data.json'),'w'), separators=(',',':'))
print('rows', len(rows), 'raw', len(raw), 'b64', len(b),
      'data.json', os.path.getsize(os.path.join(HERE,'data.json')))

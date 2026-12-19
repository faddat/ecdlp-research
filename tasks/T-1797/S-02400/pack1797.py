#!/usr/bin/env python3
"""Pack raw nwspec records (GOOD-FOLD runs only) into data1797.b64."""
import json, zlib, base64

HERE = '/Users/faddat/ecdlp-g07'
FILES = [HERE + '/spec_J32.tsv', HERE + '/spec_J64.tsv']
rows = []
for fn in FILES:
    for l in open(fn):
        t = l.split()
        if len(t) >= 20 and t[0].isdigit():
            rows.append([int(x) for x in t])
D = {}
for r in rows:
    J, curve, adds = r[0], r[1], r[2]
    ev = r[3:12]; el = r[12:21]
    for i in range(9):
        lag = i + 2
        D.setdefault((J, lag), {})
        D[(J, lag)].setdefault(curve, [0, 0])
        D[(J, lag)][curve][0] += ev[i]
        D[(J, lag)][curve][1] += el[i]
blob = {'J%d_lag%d' % (J, lag): {str(c): v for c, v in cells.items()} for (J, lag), cells in D.items()}
b = base64.b64encode(zlib.compress(json.dumps(blob).encode(), 9))
open(HERE + '/data1797.b64', 'wb').write(b)
print('rows', len(rows), 'keys', len(blob))

#!/usr/bin/env python3
"""Pack runs.tsv into data.json, column-major, deflate then base64.  The seed and the censor
cap are dropped because they are a function of the design: seed = (instance*1000003 +
bits*61) mod 2^32 and cap = 40*sqrt(m)*sqrt(1+x)*sqrt(r) + 100000; the thirty cycle-detection histogram
columns are dropped because this analysis reads none of them.  verify.py rebuilds the
derivable ones and zeroes the dropped ones on both paths,
so a packed row cannot disagree with the grid it claims to come from.  One row is kept per
(bits, m, DB, escape, instance)."""
import base64, json, os, zlib
HERE = os.path.dirname(os.path.abspath(__file__))
NCOL = 49
NMAIN = 19
KEEP = [0, 1, 2, 3, 4, 5, 6] + list(range(9, NMAIN))
rows = []
for line in open(os.path.join(HERE, 'runs.tsv')):
    t = line.split()
    if len(t) == NCOL: rows.append([int(t[i]) for i in KEEP])
rows.sort()
uniq = {}
for row in rows:
    uniq.setdefault((row[0], row[1], row[2], row[3], row[4]), row)
rows = [uniq[k] for k in sorted(uniq)]
cols = [list(c) for c in zip(*rows)]
raw = json.dumps({'cols': cols}, separators=(',', ':')).encode()
blob = json.dumps({'runs': base64.b64encode(zlib.compress(raw, 9)).decode()},
                  separators=(',', ':'))
open(os.path.join(HERE, 'data.json'), 'w').write(blob)
print('rows %d  raw %d  data.json %d bytes' % (len(rows), len(raw), len(blob)))

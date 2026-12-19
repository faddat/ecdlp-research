#!/usr/bin/env python3
"""Pack both run tables into data.json, column-major, deflate then base64.

One row is kept per (bits, DB, escape, instance); the engine is deterministic given those
four, so a repeated row is byte-identical.

Three of the forty-nine columns are dropped because they are a function of the design:
r and the overall additions cap follow from (bits, instance), and the seed is
(instance*1000003 + bits*61) mod 2^32.  verify.py rebuilds them, so a packed row cannot
quietly disagree with the grid it claims to come from.
"""
import base64, json, os, sys, zlib

HERE = os.path.dirname(os.path.abspath(__file__))
NCOL = 49
KEEP = [0, 1, 2, 3, 4, 5] + list(range(9, NCOL))
# The second curve family is shipped at the two extreme DB and one in the middle, which
# is what the replication and the across-DB test need; its remaining cells are reported
# in REPORT.md and are reproduced by driver.py from curves_general44.json.
FILES = {'runs': ('runs.tsv', None), 'runs_general44': ('runs_general44.tsv', (6, 10, 14))}

out = {}
total_rows = 0
for key, (name, keep_db) in sorted(FILES.items()):
    rows = []
    for line in open(os.path.join(HERE, name)):
        t = line.split()
        if len(t) != NCOL: continue
        if keep_db is not None and int(t[1]) not in keep_db: continue
        rows.append([int(t[i]) for i in KEEP])
    rows.sort()
    uniq = {}
    for row in rows:
        uniq.setdefault((row[0], row[1], row[2], row[3]), row)
    rows = [uniq[k] for k in sorted(uniq)]
    cols = [list(c) for c in zip(*rows)]
    raw = json.dumps({'cols': cols}, separators=(',', ':')).encode()
    out[key] = base64.b64encode(zlib.compress(raw, 9)).decode()
    total_rows += len(rows)
    print('%-16s rows %5d  raw %8d  packed %8d' % (key, len(rows), len(raw), len(out[key])))

blob = json.dumps(out, separators=(',', ':'))
open(os.path.join(HERE, 'data.json'), 'w').write(blob)
print('data.json %d bytes, %d rows, headroom in a 262144 artifact budget: %d'
      % (len(blob), total_rows, 262144 - len(blob)))

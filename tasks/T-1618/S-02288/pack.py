#!/usr/bin/env python3
"""Pack both instance sets and the raw run records into data.b64.

The runs are stored column by column rather than row by row, and as integers rather than
decimal strings: a column holds values of one kind and similar magnitude, which is what the
deflate window can use, and it cuts the blob from 240 KB to about 115 KB.  No value is
dropped or derived: the verifier rebuilds the identical rows from the columns, and reading
runs_all.tsv directly gives the same result, which the two runs vblob.txt and vfull.txt show.
"""
import json, zlib, base64, os
HERE = os.path.dirname(os.path.abspath(__file__))
rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(HERE,'runs_all.tsv'))]
ncol = len(rows[0])
cols = []
for c in range(ncol):
    v = [r[c] for r in rows]
    if c: v = [int(x) for x in v]          # column 0 is the arm name
    cols.append(v)
blob = json.dumps({'inst44': json.load(open(os.path.join(HERE,'inst44.json')))['instances'],
                   'inst48': json.load(open(os.path.join(HERE,'inst48.json')))['instances'],
                   'cols': cols,
                   'header': ['tag','bits','J','DB','capmult','idx','curve','okflag','r','seed',
                              'solved','k','adds','dps','dp_entries','useless','escapes',
                              'capped','restarts','degen']
                             + ['lagdet%d' % g for g in range(2,17)]
                             + ['lagentry%d' % g for g in range(2,17)]},
                  separators=(',',':'))
b = base64.b64encode(zlib.compress(blob.encode(), 9))
open(os.path.join(HERE,'data.b64'),'wb').write(b)
print('blob %d bytes, b64 %d bytes, rows %d, columns %d' % (len(blob), len(b), len(rows), ncol))

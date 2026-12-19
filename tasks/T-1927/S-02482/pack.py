#!/usr/bin/env python3
"""Pack runs.tsv into a column-major zlib+base64 blob.  Columns that a verifier can rebuild
from the curve file and the published rules (DB, seed, jseed, maxadds, r) are dropped, and so
are the 30 cycle-histogram columns, which this analysis does not use.  The recovered scalar k
is kept, because dropping it would make the scalar check vacuous."""
import base64, json, zlib
HEAD = 'arm emode i curve tgt ok DB seed jseed maxadds'.split()
FIELDS = 'solved k adds dps entries useless escapes capped restarts degen'.split()
KEEP = ['arm', 'emode', 'i', 'curve', 'tgt', 'ok'] + FIELDS
rows, seen = [], set()
for line in open('runs.tsv'):
    t = line.rstrip('\n').split('\t')
    if len(t) != len(HEAD) + 40: continue
    rec = {'arm': t[0]}
    for k, nm in enumerate(HEAD[1:], start=1): rec[nm] = int(t[k])
    for k, nm in enumerate(FIELDS): rec[nm] = int(t[len(HEAD) + k])
    key = (rec['arm'], rec['emode'], rec['i'])
    if key in seen: continue
    seen.add(key); rows.append(rec)
rows.sort(key=lambda r: (r['arm'], r['emode'], r['i']))
cols = [[r[c] for r in rows] for c in KEEP]
b64 = base64.b64encode(zlib.compress(json.dumps(cols, separators=(',', ':')).encode(), 9)).decode()
json.dump({'columns': KEEP, 'rows': len(rows), 'b64': b64}, open('data.json', 'w'))
print('rows %d, data.json %d bytes' % (len(rows), len(open('data.json').read())))

#!/usr/bin/env python3
"""Pack runs.tsv column-major.  Derivable columns (seed, maxadds) and the 30 cycle-histogram
columns are dropped; the recovered scalar k is kept so the scalar check stays real."""
import base64, json, zlib
HEAD = 'DB emode i curve tgt ok seed maxadds'.split()
FIELDS = 'solved k adds dps entries useless escapes capped restarts degen'.split()
KEEP = ['DB','emode','i','curve','tgt','ok'] + FIELDS
rows, seen = [], set()
for line in open('runs.tsv'):
    t = line.rstrip('\n').split('\t')
    if len(t) != len(HEAD) + 40: continue
    rec = {nm: int(t[k]) for k, nm in enumerate(HEAD)}
    for k, nm in enumerate(FIELDS): rec[nm] = int(t[len(HEAD) + k])
    key = (rec['DB'], rec['emode'], rec['i'])
    if key in seen: continue
    seen.add(key); rows.append(rec)
rows.sort(key=lambda r: (r['DB'], r['emode'], r['i']))
cols = [[r[c] for r in rows] for c in KEEP]
b64 = base64.b64encode(zlib.compress(json.dumps(cols, separators=(',',':')).encode(), 9)).decode()
json.dump({'columns': KEEP, 'rows': len(rows), 'b64': b64}, open('data.json','w'))
print('rows %d, data.json %d bytes' % (len(rows), len(open('data.json').read())))

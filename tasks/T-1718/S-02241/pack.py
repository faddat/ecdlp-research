#!/usr/bin/env python3
"""Pack both instance sets and the raw run records into data.b64 (zlib+base64 JSON)."""
import json, zlib, base64, os
HERE = os.path.dirname(os.path.abspath(__file__))
gen = json.load(open(os.path.join(HERE,'inst44gen.json')))['instances']
cm  = json.load(open(os.path.join(HERE,'inst44cm.json')))['instances']
runs = [l.rstrip('\n').split('\t') for l in open(os.path.join(HERE,'runs.tsv'))]
blob = json.dumps({'inst_gen': gen, 'inst_cm': cm, 'runs': runs,
                   'header': ['tag','A','emode','J','DB','capmult','idx','curve','okflag','r',
                              'solved','k','adds','dps','escapes','capped','restarts','degen']
                             + ['lag%d'%g for g in range(2,17)]},
                  separators=(',',':'))
b = base64.b64encode(zlib.compress(blob.encode(), 9))
open(os.path.join(HERE,'data.b64'),'wb').write(b)
print('runs %d  blob %d bytes  b64 %d bytes' % (len(runs), len(blob), len(b)))

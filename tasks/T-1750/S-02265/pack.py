#!/usr/bin/env python3
"""Pack both instance sets and the raw run records into data.b64."""
import json, zlib, base64, os
HERE = os.path.dirname(os.path.abspath(__file__))
blob = json.dumps({'inst48': json.load(open(os.path.join(HERE,'inst48.json')))['instances'],
                   'inst52': json.load(open(os.path.join(HERE,'inst52.json')))['instances'],
                   'runs': [l.rstrip('\n').split('\t') for l in open(os.path.join(HERE,'runs.tsv'))],
                   'header': ['tag','bits','A','J','DB','capmult','idx','curve','okflag','r',
                              'solved','k','adds','dps','escapes','capped','restarts','degen']
                             + ['lag%d'%g for g in range(2,17)]}, separators=(',',':'))
b = base64.b64encode(zlib.compress(blob.encode(), 9))
open(os.path.join(HERE,'data.b64'),'wb').write(b)
print('blob %d bytes, b64 %d bytes' % (len(blob), len(b)))

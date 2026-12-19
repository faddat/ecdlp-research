#!/usr/bin/env python3
"""Pack instance sets (44/48/52) and raw run records into data7.b64."""
import json, zlib, base64
HERE = '/Users/faddat/ecdlp-g07'
s41 = json.load(open(HERE + '/s2241_data.json'))
s65 = json.load(open('/tmp/inst_4852.json'))
runs = [l.rstrip('\n').split('\t') for l in open(HERE + '/runs_g07.tsv')]
blob = json.dumps({'inst44': s41['inst_cm'], 'inst48': s65['inst48'], 'inst52': s65['inst52'],
                   'runs': runs,
                   'header': ['tag','bits','A','J','DB','capmult','idx','curve','okflag','r',
                              'solved','k','adds','dps','escapes','capped','restarts','degen']
                              + ['lag%d' % g for g in range(2,17)]},
                  separators=(',',':'))
b = base64.b64encode(zlib.compress(blob.encode(), 9))
open(HERE + '/data7.b64', 'wb').write(b)
print('blob %d bytes, b64 %d bytes' % (len(blob), len(b)))

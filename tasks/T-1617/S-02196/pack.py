#!/usr/bin/env python3
"""Pack the instance sets and the raw per-run records into one zlib+base64 artifact."""
import base64, json, sys, zlib
blob = {}
for tag, inst, runs in (('44','inst44.json','runs44.tsv'), ('48','inst48.json','runs48.tsv')):
    blob[tag] = {'inst': json.load(open(inst)), 'runs': open(runs).read()}
raw = json.dumps(blob, separators=(',',':')).encode()
enc = base64.b64encode(zlib.compress(raw, 9)).decode()
open('data.b64','w').write(enc)
print(f'raw {len(raw)} bytes -> data.b64 {len(enc)} chars')

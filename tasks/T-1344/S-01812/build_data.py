import json,zlib,base64
raw=json.load(open('raw.json')); cs=json.load(open('curves.json'))
keys=['ci','pat','L','s','found','ops','stored','dps','useless','restarts','escapes','fruit']
rows=[[r[k] for k in keys] for r in raw['rows']]
rows.sort()
blob=base64.b64encode(zlib.compress(json.dumps(rows,separators=(',',':')).encode(),9)).decode()
out=dict(curves=cs,params=raw['params'],mr={str(k):v for k,v in raw['mr'].items()},keys=keys,rows_b64z=blob)
json.dump(out,open('data.json','w'))
import os; print(os.path.getsize('data.json'))

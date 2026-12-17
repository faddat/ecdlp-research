import sys, json, base64, zlib, math
sys.path.insert(0, '.')
from cmlib import fundamental_table
from cmanalysis import HS, KAPPAS, cost
out = json.load(open('scan_out.json'))
d = json.loads(zlib.decompress(base64.b64decode(open('../census_data.b64').read())))
bmin = {row['r']: row['Bmin'] for row in d['rows']}; binof = {row['r']: row['bin'] for row in d['rows']}
fullf = fundamental_table('h_all.txt', 400000)
Ds = [n for n, h in fullf if h <= 128]
import lzma
tab = bytes(h if h <= 128 else 0 for n, h in fullf)
open('htab.z85', 'w').write(base64.b85encode(lzma.compress(tab, preset=9 | lzma.PRESET_EXTREME)).decode())
recs = []
for r, reps in out:
    rec = dict(r=r, bin=binof[r], bmin=bmin[r], nreps=len(reps), frontier={}, cm={})
    for H in HS:
        c = [x for x in reps if x[1] <= H]
        if c:
            x = min(c, key=lambda x: (x[5], x[1], x[0])); rec['frontier'][str(H)] = [x[0], x[2], x[3], x[5]]
    for kap in KAPPAS:
        best = min(((cost(r, kap, x[0], x[1], x[5], Ds), x) for x in reps), key=lambda z: (z[0], z[1][0]))
        x = best[1]; rec['cm'][str(kap)] = [x[0], x[2], x[3], x[5]]
    recs.append(rec)
open('cmdata.z85', 'w').write(base64.b85encode(zlib.compress(json.dumps(recs, separators=(',', ':')).encode(), 9)).decode())
import os; print(len(tab), os.path.getsize('htab.z85'), os.path.getsize('cmdata.z85'))

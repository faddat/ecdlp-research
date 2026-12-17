import json, zlib, base64, os, glob
from analyze import PF
def groups(files):
    G = {}; cur = None
    for f in files:
        R = json.load(open(f)); cur = R['curves']
        for w in R['rows']:
            d = dict(w)
            for i, x in enumerate(w['cyc']): d['c%d' % i] = x
            d['ok'] = int(w['rec'] == w['n'] and w['ver'] == 1 and not w['cens']); d['dn'] = 0 if w['cens'] else (w['rec'] - w['n']) % cur[w['curve']]['r']
            G.setdefault((w['curve'], w['v'], w['db']), []).append([d[k] for k in PF])
    return cur, [dict(curve=k[0], v=k[1], db=k[2], rows=v) for k, v in sorted(G.items())]
cur, main = groups(['results.json', 'results_cap4.json', 'results_g2esc.json', 'results_extra.json'])
_, tune = groups(sorted(glob.glob('tune_*.json')))
for g in tune:
    for r in g['rows']:
        for i in (0, 4, 5, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19): r[i] = 0
raw = json.dumps(dict(curves=cur, groups=main, tune=tune), separators=(',', ':')).encode()
open('results.z85', 'w').write(base64.b85encode(zlib.compress(raw, 9)).decode())
print(len(raw), os.path.getsize('results.z85'), sum(len(g['rows']) for g in main), sum(len(g['rows']) for g in tune))

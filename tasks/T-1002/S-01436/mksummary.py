import sys, json, math, base64, zlib, lzma
sys.path.insert(0, '.')
from cmlib import fundamental_table
from cmanalysis import HS, KAPPAS, cost, summarize
recs = json.loads(zlib.decompress(base64.b85decode(open('cmdata.z85').read())))
full = fundamental_table('h_all.txt', 400000); HT = {n: h for n, h in full if h <= 128}; Ds = sorted(HT)
proxy = json.load(open('summary.json'))['proxy']
rows = []
for x in recs:
    r = x['r']; row = dict(r=r, bin=x['bin'], bmin=x['bmin'], nreps=x['nreps'])
    for H in HS: row[f'B{H}'] = x['frontier'][str(H)][3] if str(H) in x['frontier'] else None
    for kap in KAPPAS:
        c = x['cm'][str(kap)]
        row[f'cm{kap}'] = (cost(r, kap, c[0], HT[c[0]], c[3], Ds), c[0], HT[c[0]], c[1], c[2], r + 1 + c[1], c[3])
    rows.append(row)
res = summarize(rows, proxy)
json.dump(res, open('summary_cm.json', 'w'), separators=(',', ':'))
for b, e in res['bins'].items():
    print(b, e['n'], 'Bmin', e['median_bmin'], 'B1', e['B1']['median'], 'B8', e['B8']['median'], 'B32', e['B32']['median'], 'B128', e['B128']['median'], e['B128']['ci'], 'Wcm', [round(e[f'Wcm{k}']['median']) for k in KAPPAS], 'Wrand', round(e.get('W_random_proxy', 0)), 'h*', e['Wcm1']['h_median'], 'D*', e['Wcm1']['D_median'])
print({k: v for k, v in res.items() if k.startswith('slope')})

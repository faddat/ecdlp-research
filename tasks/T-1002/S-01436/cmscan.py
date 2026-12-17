import sys, json, math, time, base64, zlib
from multiprocessing import Pool
sys.path.insert(0, '.')
from cmlib import *
DMAX, HMAX = 400000, 128
FUND = [(n, h) for n, h in fundamental_table('h_all.txt', DMAX) if h <= HMAX]
PR = small_primes()
def scan(r):
    reps = []
    for n, h in FUND:
        res = cornacchia4(r, n)
        if res is None: continue
        t, v = res
        for sgn in (1, -1):
            N = r + 1 + sgn * t
            if t == 0 and sgn == -1: continue
            reps.append((n, h, sgn * t, v, N, pplus(N, PR)))
    return r, reps
if __name__ == '__main__':
    d = json.loads(zlib.decompress(base64.b64decode(open('../census_data.b64').read())))
    bins = {}
    for row in d['rows']: bins.setdefault(row['bin'], []).append(row['r'])
    print({k: len(v) for k, v in bins.items()})
    per = int(sys.argv[1])
    primes = []
    for k in sorted(bins): primes += sorted(bins[k])[:per]
    t0 = time.time()
    with Pool(10) as pl: out = pl.map(scan, primes, chunksize=1)
    json.dump(out, open('scan_out.json', 'w'), separators=(',', ':'))
    print('primes', len(out), 'reps', sum(len(x[1]) for x in out), 'sec', round(time.time() - t0, 1))

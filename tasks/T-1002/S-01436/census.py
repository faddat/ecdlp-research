# Exact Hasse-interval smoothness census, written from scratch. usage: python3 census.py in.json out.json
import json, math, sys
import numpy as np
from multiprocessing import Pool
BMAX = 20000
GRID = [50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000]
def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, math.isqrt(n) + 1):
        if s[i]: s[i*i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]
PR = primes_upto(BMAX)
def analyse(r):
    T = math.isqrt(4 * r); lo = r + 1 - T; hi = r + 1 + T; L = hi - lo + 1
    res = np.arange(lo, hi + 1, dtype=np.int64)
    big = np.zeros(L, dtype=np.int32)
    for p in PR:
        st = (-lo) % p
        if st >= L: continue
        big[st::p] = p
        pk = p
        while pk <= hi:
            s2 = (-lo) % pk
            if s2 >= L: break
            res[s2::pk] //= p
            pk *= p
    sm = res == 1
    bigs = big[sm]
    counts = {str(B): int(np.count_nonzero(bigs <= B)) for B in GRID}
    Bmin = int(bigs.min())
    wit = [int(lo + j) for j in np.nonzero(sm & (big == Bmin))[0][:20]]
    return dict(r=r, T=T, lo=lo, hi=hi, L=L, Bmin=Bmin, witnesses=wit, smooth_counts=counts)
if __name__ == '__main__':
    D = json.load(open(sys.argv[1]))
    rs = [x['r'] for x in D['census']]
    with Pool(8) as pool:
        out = pool.map(analyse, rs, chunksize=1)
    json.dump(out, open(sys.argv[2], 'w'))
    print('done', len(out))

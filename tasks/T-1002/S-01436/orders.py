import json, math, sys
import numpy as np
BMAX = 20000
GRID = [50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000]
def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, math.isqrt(n) + 1):
        if s[i]: s[i*i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]
PR = primes_upto(BMAX)
D = json.load(open('census_in.json'))
S = D['curve_samples']
out = []
for rec in S:
    r = rec['r']; T = math.isqrt(4 * r)
    N = np.array(rec['orders'], dtype=np.int64)
    assert ((N >= r + 1 - T) & (N <= r + 1 + T)).all()
    res = N.copy(); big = np.zeros(len(N), dtype=np.int32)
    for p in PR:
        m = (res % p == 0)
        if not m.any(): continue
        big[m] = p
        idx = np.nonzero(m)[0]; sub = res[idx]
        while True:
            mm = (sub % p == 0)
            if not mm.any(): break
            sub[mm] //= p
        res[idx] = sub
    sm = res == 1
    counts = {str(B): int(np.count_nonzero(sm & (big <= B))) for B in GRID}
    out.append(dict(r=r, n=len(N), smooth_counts=counts))
json.dump(out, open('orders_out.json', 'w'))
print('done', len(out))

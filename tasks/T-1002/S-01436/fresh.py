# Independent point counting (Legendre sum, numpy) of fresh random curves over stored primes; own seed.
import json, math, sys
import numpy as np
D = json.load(open('census_in.json'))
cens = json.load(open('census_out.json'))
cmap = {c['r']: c for c in cens}
rng = np.random.default_rng(987654321)
def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, math.isqrt(n) + 1):
        if s[i]: s[i*i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]
PR = primes_upto(5000)
def lpf_smooth(N):
    x = N; ok = True
    for p in PR:
        while x % p == 0: x //= p
    return x == 1
out = {}
for binname, k, ncurve in (('16-19', 8, 150), ('20-23', 6, 100)):
    rs = [c['r'] for c in D['census'] if c['bin'] == binname]
    pick = [rs[i] for i in sorted(rng.choice(len(rs), k, replace=False))]
    tot = 0; sm = 0; uni_num = 0; uni_den = 0
    for r in pick:
        x = np.arange(r, dtype=np.int64)
        sq = (x * x) % r
        chi = np.full(r, -1, dtype=np.int8); chi[sq] = 1; chi[0] = 0
        x3 = (x * x % r) * x % r
        T = math.isqrt(4 * r)
        done = 0
        while done < ncurve:
            a = int(rng.integers(0, r)); b = int(rng.integers(0, r))
            if (4 * a**3 + 27 * b * b) % r == 0: continue
            f = (x3 + a * x + b) % r
            N = r + 1 + int(chi[f].astype(np.int64).sum())
            assert abs(N - (r + 1)) <= T
            tot += 1; done += 1; sm += lpf_smooth(N)
        uni_num += cmap[r]['smooth_counts']['5000']; uni_den += cmap[r]['L']
    out[binname] = dict(primes=k, curves=tot, random_rate=sm / tot, uniform_rate_same_primes=uni_num / uni_den)
    print(binname, out[binname], flush=True)
json.dump(out, open('fresh_out.json', 'w'))

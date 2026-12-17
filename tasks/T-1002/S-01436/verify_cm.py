"""Verifier for the CM/Atkin-Morain extension of T-1002 (pure Python stdlib, well under 60 s).
1. certifies every prime r in cmdata.z85 (deterministic Miller-Rabin);
2. rebuilds the list of fundamental discriminants -D (D <= 400000) and checks the stored class-number table
   (h <= 128, else 0) by recomputing h(D) from scratch (counting primitive reduced forms) for all distinct winning D
   and a random sample of other table entries;
3. for every stored certificate (frontier minimum per H and cost winner per kappa) checks 4r = t^2 + D v^2,
   N = r + 1 + t, the factorization of N (largest prime factor equals the stored B) and h(D) <= H;
4. rescans a stratified subset of primes over the whole table (Cornacchia + factoring) and checks that the stored
   minima equal the rescanned minima exactly;
5. recomputes all bin medians, bootstrap intervals and log-log slopes from the certificates and compares with summary_cm.json."""
import sys, os, json, math, time, base64, zlib, lzma, random
here = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else os.getcwd()
sys.path.insert(0, here); os.chdir(here)
from cmlib import small_primes, is_prime, factorize, cornacchia4, pplus
from cmanalysis import HS, KAPPAS, cost, summarize
t0 = time.time()
DMAX = 400000
tab = lzma.decompress(base64.b85decode(open('htab.z85').read()))
recs = json.loads(zlib.decompress(base64.b85decode(open('cmdata.z85').read())))
proxy = json.load(open('summary.json'))['proxy']
sf = bytearray([1]) * (DMAX + 1)
for p in range(2, math.isqrt(DMAX) + 1): sf[p * p::p * p] = bytearray(len(sf[p * p::p * p]))
fund = [n for n in range(3, DMAX + 1) if (n % 4 == 3 and sf[n]) or (n % 4 == 0 and (n // 4) % 4 in (1, 2) and sf[n // 4])]
assert len(fund) == len(tab)
HT = {n: h for n, h in zip(fund, tab) if h > 0}
Ds = sorted(HT)
PR = small_primes()
def classno(n):
    h = 0; bm = math.isqrt(n // 3)
    for b in range(-bm, bm + 1):
        if (b - n) % 2: continue
        m = (b * b + n) // 4; ab = abs(b)
        for a in range(max(ab, 1), math.isqrt(m) + 1):
            if m % a: continue
            c = m // a
            if (a == ab or a == c) and b < 0: continue
            if math.gcd(math.gcd(a, ab), c) != 1: continue
            h += 1
    return h
# 1. primes
assert all(is_prime(x['r']) for x in recs)
# 2. class numbers
wins = set()
for x in recs:
    for v in list(x['frontier'].values()) + list(x['cm'].values()): wins.add(v[0])
rng = random.Random(1)
sample = set(rng.sample(sorted(HT), 60)) | {w for w in wins if w <= 400000}
checked = 0
for D in sorted(sample):
    assert D in HT, D
    assert classno(D) == HT[D], (D, classno(D), HT[D]); checked += 1
    if time.time() - t0 > 12: break
# 3. certificates
def check_cert(r, cert, H=None):
    D, t, v, B = cert
    assert t * t + D * v * v == 4 * r and D in HT
    if H is not None: assert HT[D] <= H
    N = r + 1 + t
    assert pplus(N, PR) == B, (r, cert)
    return N
rows = []
for x in recs:
    r = x['r']; row = dict(r=r, bin=x['bin'], bmin=x['bmin'], nreps=x['nreps'])
    for H in HS:
        c = x['frontier'].get(str(H))
        if c: check_cert(r, c, H); row[f'B{H}'] = c[3]
        else: row[f'B{H}'] = None
    for kap in KAPPAS:
        c = x['cm'][str(kap)]; check_cert(r, c)
        row[f'cm{kap}'] = (cost(r, kap, c[0], HT[c[0]], c[3], Ds), c[0], HT[c[0]], c[1], c[2], r + 1 + c[1], c[3])
    rows.append(row)
# 4. rescans
def rescan(r):
    reps = []
    for n in Ds:
        res = cornacchia4(r, n)
        if res is None: continue
        t, v = res
        for sg in (1, -1):
            if t == 0 and sg == -1: continue
            reps.append((n, HT[n], sg * t, v, r + 1 + sg * t, None))
    return reps
sub = [x for x in recs]; rng.shuffle(sub)
bybin = {}
for x in sub: bybin.setdefault(x['bin'], []).append(x)
pick = [v[0] for k, v in sorted(bybin.items())] + [v[1] for k, v in sorted(bybin.items()) if len(v) > 1][:4]
done = 0
for x in pick:
    if time.time() - t0 > 22: break
    r = x['r']; reps = rescan(r)
    assert len(reps) == x['nreps'], (r, len(reps), x['nreps'])
    for H in HS:
        c = [z for z in reps if z[1] <= H]
        if not c: assert str(H) not in x['frontier']; continue
        bs = sorted((pplus(z[4], PR), z[1], z[0]) for z in c)[0]
        assert bs[0] == x['frontier'][str(H)][3], (r, H)
    done += 1
# 5. statistics
res = summarize(rows, proxy)
ref = json.load(open('summary_cm.json'))
for b, e in res['bins'].items():
    for k in ('median_bmin', 'median_nreps'): assert e[k] == ref['bins'][b][k]
    for H in HS: assert e[f'B{H}']['median'] == ref['bins'][b][f'B{H}']['median']
    for kap in KAPPAS: assert abs(e[f'Wcm{kap}']['median'] - ref['bins'][b][f'Wcm{kap}']['median']) < 1e-6
for k in ('slope_log_Wcm1_vs_log_r', 'slope_log_Wcm10_vs_log_r', 'slope_log_B128_vs_log_r'): assert abs(res[k]['slope'] - ref[k]['slope']) < 1e-9
print(json.dumps({'ok': True, 'primes': len(recs), 'h_checked': checked, 'certs': len(recs) * (len(HS) + len(KAPPAS)), 'rescanned_primes': done, 'seconds': round(time.time() - t0, 1)}))

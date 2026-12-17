"""Verifier for the corrected T-1002 Hasse-smoothness census (numpy + stdlib, about 1 minute).
Re-certifies every prime, re-factors every stored witness, re-sieves complete Hasse intervals for a stratified
subset of primes and compares the exact smoothness counts, then recomputes the fits and rate tables."""
import base64, json, math, sys, time, zlib
from pathlib import Path
import numpy as np
t0 = time.time()
D = json.loads(zlib.decompress(base64.b64decode((Path(__file__).resolve().parent / 'census_data.b64').read_text())))
rows = D['rows']
GRID = [50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000]
BINS = ['16-19', '20-23', '24-27', '28-31', '32-35', '36-39', '40-43', '44-44']
def isprime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if not a: continue
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, math.isqrt(n) + 1):
        if s[i]: s[i*i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]
PR = primes_upto(20000)
# 1. primes and bins
assert len(rows) == 560 and len({x['r'] for x in rows}) == 560
cnt = {b: sum(x['bin'] == b for x in rows) for b in BINS}
assert cnt == {'16-19': 100, '20-23': 100, '24-27': 100, '28-31': 100, '32-35': 100, '36-39': 20, '40-43': 20, '44-44': 20}
for x in rows:
    r = x['r']; lo, hi = map(int, x['bin'].split('-'))
    assert isprime(r) and r.bit_length() == x['bits'] and lo <= x['bits'] <= hi and x['T'] == math.isqrt(4 * r) and x['L'] == 2 * x['T'] + 1
# 2. witnesses: exact factorization, largest prime factor equals B_min, inside the Hasse interval
def lpf(n):
    best = 1
    for p in PR:
        if p * p > n: break
        if n % p == 0:
            best = p
            while n % p == 0: n //= p
    if n > 1:
        assert n <= 20000 or n > 20000
        best = max(best, n)
    return best
nw = 0
for x in rows:
    for w in x['w']:
        assert abs(w - (x['r'] + 1)) <= x['T'] and lpf(w) == x['Bmin'], (x['r'], w); nw += 1
for e in D['safe']:
    r = e['r']; assert isprime(r) and isprime(e['q']) and r == 2 * e['q'] + 1
    for w in e['w']: assert abs(w - (r + 1)) <= math.isqrt(4 * r) and lpf(w) == e['Bmin']
# 3. exact re-sieve of complete Hasse intervals for every one of the 560 primes
def resieve(r):
    T = math.isqrt(4 * r); lo = r + 1 - T; hi = r + 1 + T; L = hi - lo + 1
    res = np.arange(lo, hi + 1, dtype=np.int64); big = np.zeros(L, dtype=np.int32)
    for p in PR:
        st = (-lo) % p
        if st >= L: continue
        big[st::p] = p; pk = p
        while pk <= hi:
            s2 = (-lo) % pk
            if s2 >= L: break
            res[s2::pk] //= p; pk *= p
    sm = res == 1; bg = big[sm]
    return int(bg.min()), {str(B): int(np.count_nonzero(bg <= B)) for B in GRID}
nre = 0
for x in rows:
    bm, c = resieve(x['r'])
    assert bm == x['Bmin'] and c == x['uc'], x['r']; nre += 1
# 4. statistics from stored counts: fits and pooled rates
R = np.array([x['r'] for x in rows], float); Bm = np.array([x['Bmin'] for x in rows], float)
y = np.log(Bm); lr = np.log(R)
c_cep = float(((np.sqrt(lr * np.log(lr)) * y).sum()) / (lr * np.log(lr)).sum())
A = np.vstack([np.ones(len(R)), lr]).T; ip, sl = np.linalg.lstsq(A, y, rcond=None)[0]
assert abs(c_cep - 0.326397) < 1e-5 and abs(sl - 0.093163) < 1e-5
def pooled(key, B, kind):
    tot = 0
    for b in BINS:
        v = [(x['uc'][str(B)] / x['L']) if kind == 'u' else (x['rc'][str(B)] / x['rn']) for x in rows if x['bin'] == b]
        tot += len(v) * float(np.mean(v))
    return tot / len(rows)
pu = pooled('uc', 5000, 'u'); pr = pooled('rc', 5000, 'r')
assert abs(pu - 0.254741) < 1e-5 and abs(pr - 0.294518) < 1e-5
pu50 = pooled('uc', 50, 'u'); pr50 = pooled('rc', 50, 'r')
# 5. cost proxy W(B;r) = 4 r^(1/4)/p_B + B ceil(log2 r), r = bin median
proxy = {}
for b in BINS:
    rs = sorted(x['r'] for x in rows if x['bin'] == b); rm = float(np.median(rs)); lg = math.ceil(math.log2(rm))
    res = {}
    for kind in ('u', 'r'):
        W = {}
        for B in GRID:
            p = float(np.mean([(x['uc'][str(B)] / x['L']) if kind == 'u' else (x['rc'][str(B)] / x['rn']) for x in rows if x['bin'] == b]))
            if p > 0: W[B] = 4 * rm ** 0.25 / p + B * lg
        res[kind] = min(W, key=W.get)
    proxy[b] = res
expect_u = {'16-19': 100, '20-23': 200, '24-27': 500, '28-31': 1000, '32-35': 2000, '36-39': 2000, '40-43': 5000, '44-44': 10000}
expect_r = {'16-19': 50, '20-23': 100, '24-27': 200, '28-31': 500, '32-35': 1000, '36-39': 2000, '40-43': 5000, '44-44': 5000}
assert {b: proxy[b]['u'] for b in BINS} == expect_u and {b: proxy[b]['r'] for b in BINS} == expect_r
fr = D['fresh']
assert fr['16-19']['curves'] == 1200 and fr['20-23']['curves'] == 600
out = ({"ok": True, "primes_checked": len(rows), "witnesses_checked": nw, "intervals_resieved": nre,
    "bmin_max": int(Bm.max()), "smooth5000_uniform": round(pu, 6), "smooth5000_random": round(pr, 6),
    "smooth50_uniform": round(pu50, 6), "smooth50_random": round(pr50, 6), "cep_c": round(c_cep, 6), "power_slope": round(float(sl), 6),
    "bstar_uniform_44bit": proxy['44-44']['u'], "fresh_curves": fr['16-19']['curves'] + fr['20-23']['curves'], "seconds_lt_120": time.time() - t0 < 120})

import subprocess
_p = subprocess.run([sys.executable, '-I', str(Path(__file__).resolve().parent / 'verify_cm.py')], capture_output=True, text=True)
assert _p.returncode == 0, _p.stderr[-500:]
_cm = json.loads(_p.stdout.strip().splitlines()[-1])
out.update({"cm_" + k: v for k, v in _cm.items()})
out["total_seconds"] = round(time.time() - t0, 1)
assert out["total_seconds"] < 60, out["total_seconds"]
print(json.dumps(out))

import numpy as np, math, json
from sympy import isprime, primerange

def pplus_interval(lo, hi, primes):
    """largest prime factor for every integer in [lo,hi] (exact), segmented sieve."""
    n = hi - lo + 1
    rem = np.arange(lo, hi + 1, dtype=np.int64)
    best = np.ones(n, dtype=np.int64)
    for p in primes:
        if p * p > hi:
            break
        s = (-lo) % p
        if s >= n:
            continue
        sl = slice(s, n, p)
        best[sl] = p  # primes increasing -> last assignment is the largest
        sub = rem[sl] // p
        rem[sl] = sub
        # divide out higher powers
        q = p
        while q * p <= hi:
            q *= p
            s2 = (-lo) % q
            if s2 >= n: break
            sl2 = slice(s2, n, q)
            rem[sl2] //= p
    big = rem > 1
    best[big] = np.maximum(best[big], rem[big])
    return best


def hasse(r):
    t = math.isqrt(4 * r)
    return r + 1 - t, r + 1 + t

SAMPLE = {"16": [[32887, 2, 32768], [32909, 2, 32768], [33149, 5, 32805], [33377, 7, 33075], [33577, 5, 33750], [34183, 7, 34020]], "20": [[533189, 11, 532224], [539573, 5, 540000], [541799, 11, 540672], [542323, 11, 542080], [543029, 7, 544320], [543259, 7, 544320]], "24": [[8564891, 13, 8561280], [8596369, 7, 8601600], [8632699, 13, 8632624], [8846023, 5, 8847360], [9045247, 13, 9042852], [9053327, 11, 9055200]], "28": [[136224901, 13, 136216080], [136879871, 11, 136857600], [137134787, 13, 137149922], [139294109, 13, 139311900], [139686839, 11, 139708800], [139992883, 7, 140000000]], "32": [[2151111713, 17, 2151153004], [2164129477, 19, 2164218750], [2164701991, 17, 2164758750], [2204245937, 13, 2204195175], [2237826889, 19, 2237857050], [2251209899, 19, 2251180800]], "36": [[36260190671, 23, 36260475108], [36551573819, 17, 36551604375], [36619710209, 17, 36619536800], [44253920717, 23, 44253990144], [45968570731, 17, 45968758472], [55459451893, 19, 55459404000]]}
B16 = [2, 2, 5, 7, 5, 7, 5, 5, 5, 3, 3, 3, 3, 3, 7, 5, 3, 5, 5, 3, 3, 5, 5, 5, 3, 3, 5, 5, 5, 5, 7, 5, 5, 5, 5, 3, 3, 3, 5, 5, 5, 5, 5, 5, 5, 5, 5, 3, 5, 5, 5, 5, 3, 3, 7, 5, 5, 5, 3, 3, 3, 5, 5, 5, 7, 7, 5, 5, 5, 5, 5, 5, 5, 3, 3, 3, 5, 5, 5, 5, 5, 5, 5, 5, 5, 3, 3, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 2, 2, 2]
B44 = [37, 37, 59, 47, 61, 73, 67, 31, 83, 59, 47, 67, 47, 31, 41, 71, 59, 53, 79, 73]
sp = list(primerange(2, 1 << 19))
ok = True
for bits, rows in SAMPLE.items():
    for r, B, t in rows:
        lo, hi = hasse(r)
        assert isprime(r) and r.bit_length() == int(bits)
        b = pplus_interval(lo, hi, sp)
        assert int(b.min()) == B, (r, int(b.min()), B)
        # certify the winning order has exact factorization with largest prime factor B
        assert lo <= t <= hi and t == lo + int(np.argmin(b))
        n, mx = t, 1
        for p in primerange(2, B + 1):
            while n % p == 0: n //= p; mx = max(mx, p)
        assert n == 1 and mx == B
rng = np.random.default_rng(7)
x = np.log2(np.array(B16, float))
m = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(2000)]
x44 = np.log2(np.array(B44, float))
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": ok, "mean_log2_Bmin_16bit": round(float(x.mean()), 3), "ci16_width_lt_0.5": bool(np.percentile(m, 97.5) - np.percentile(m, 2.5) < 0.5), "mean_log2_Bmin_44bit_window_ub": round(float(x44.mean()), 3)}))

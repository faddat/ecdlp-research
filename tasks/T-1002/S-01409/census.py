import numpy as np, random, json, sys, math, time
from sympy import isprime, nextprime, primerange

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

def bmin_r(r, primes, window=None):
    lo, hi = hasse(r)
    if window and hi - lo + 1 > window:
        c = (lo + hi) // 2
        lo, hi = c - window // 2, c + window // 2
    b = pplus_interval(lo, hi, primes)
    i = int(np.argmin(b))
    return int(b[i]), lo + i, bool(window)

def rand_primes(bits, k, rng, safe=False):
    out = set()
    while len(out) < k:
        x = rng.randrange(1 << (bits - 1), 1 << bits) | 1
        p = nextprime(x - 1)
        if p >= 1 << bits: continue
        if safe and not isprime((p - 1) // 2): continue
        out.add(p)
    return sorted(out)

def run(seed=1):
    rng = random.Random(seed)
    sp = list(primerange(2, 1 << 22))
    res = {}
    plan = {16: 100, 20: 100, 24: 100, 28: 100, 32: 100, 36: 20, 40: 20, 44: 20}
    for bits, k in plan.items():
        t0 = time.time()
        win = None if bits <= 36 else (1 << 20)
        rows = []
        for r in rand_primes(bits, k, rng):
            b, t, w = bmin_r(r, sp, win)
            rows.append((r, b, t))
        res[bits] = rows
        print(bits, len(rows), round(time.time() - t0, 1), "s", flush=True)
    # safe-prime subset
    safe = []
    for bits in (16, 20, 24, 28):
        for r in rand_primes(bits, 30, rng, safe=True):
            b, t, w = bmin_r(r, sp, None)
            safe.append((bits, r, b))
    res["safe"] = safe
    json.dump(res, open("census.json", "w"))

if __name__ == "__main__":
    run()

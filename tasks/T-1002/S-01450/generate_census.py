"""Step 1: Generate fresh deterministic prime census (560 primes across 16-44 bits)
plus 40 certified safe primes (r = 2q+1 with P+(r+1) > r^0.4), and run exact
segmented int64 Hasse-interval sieves for all 600 primes."""
import json, math, random, time
from pathlib import Path
import numpy as np

OUT_DIR = Path(__file__).resolve().parent
SEED = 202612171002
BINS = [
    ("16-19", 16, 19, 100),
    ("20-23", 20, 23, 100),
    ("24-27", 24, 27, 100),
    ("28-31", 28, 31, 100),
    ("32-35", 32, 35, 100),
    ("36-39", 36, 39, 20),
    ("40-43", 40, 43, 20),
    ("44-44", 44, 44, 20),
]
SAFE_PER_BIN = 5
GRID = [50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000]
BMAX = 20000


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    # Deterministic for all n < 2^64 (Sinclair 2011)
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_upto(n: int):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, math.isqrt(n) + 1):
        if s[i]:
            s[i * i :: i] = False
    return [int(x) for x in np.nonzero(s)[0]]


PR = primes_upto(BMAX)
PR65 = primes_upto(65536)


def rho(n: int) -> int:
    if n % 2 == 0:
        return 2
    for c in range(1, 2000):
        x = y = 2
        d = 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = math.gcd(abs(x - y), n)
        if d != n:
            return d
    raise RuntimeError(f"rho failed on {n}")


def factorize(n: int) -> dict:
    f = {}
    for p in PR65:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            f[p] = e
    if n > 1:
        stack = [n]
        while stack:
            m = stack.pop()
            if m == 1:
                continue
            if is_prime(m):
                f[m] = f.get(m, 0) + 1
            else:
                d = rho(m)
                stack.append(d)
                stack.append(m // d)
    return dict(sorted(f.items()))


def pplus(n: int) -> int:
    return max(factorize(n)) if n > 1 else 1


def sieve_hasse(r: int):
    T = math.isqrt(4 * r)
    lo = r + 1 - T
    hi = r + 1 + T
    L = hi - lo + 1
    CHUNK = 1 << 18
    counts = {B: 0 for B in GRID}
    bmin = BMAX + 1
    witnesses = []

    pp_list = []
    for p in PR:
        pks = []
        pk = p
        while pk <= hi:
            pks.append(pk)
            pk *= p
        pp_list.append((p, pks))

    for c0 in range(lo, hi + 1, CHUNK):
        c1 = min(c0 + CHUNK - 1, hi)
        clen = c1 - c0 + 1
        res = np.arange(c0, c1 + 1, dtype=np.int64)
        big = np.zeros(clen, dtype=np.int32)
        for p, pks in pp_list:
            st = (-c0) % p
            if st >= clen:
                continue
            big[st::p] = p
            for pk in pks:
                s2 = (-c0) % pk
                if s2 >= clen:
                    break
                res[s2::pk] //= p
        sm = res == 1
        if np.any(sm):
            idxs = np.nonzero(sm)[0]
            bg = big[idxs]
            m = int(bg.min())
            if m < bmin:
                bmin = m
                witnesses = [int(c0 + int(idxs[i])) for i in np.nonzero(bg == m)[0][:3]]
            elif m == bmin and len(witnesses) < 3:
                for i in np.nonzero(bg == m)[0]:
                    if len(witnesses) < 3:
                        witnesses.append(int(c0 + int(idxs[i])))
            for B in GRID:
                counts[B] += int(np.count_nonzero(bg <= B))

    assert bmin <= BMAX and witnesses, f"No smooth integer <= {BMAX} for r={r}"
    # Verify witnesses exactly
    for w in witnesses:
        assert abs(w - (r + 1)) <= T and pplus(w) == bmin
    return {
        "r": r,
        "bits": r.bit_length(),
        "T": T,
        "L": L,
        "Bmin": bmin,
        "w": witnesses,
        "uc": {str(B): counts[B] for B in GRID},
    }


def main():
    t0 = time.time()
    rng = random.Random(SEED)
    rows = []
    seen = set()
    for name, b_lo, b_hi, count in BINS:
        lo_val = 1 << (b_lo - 1)
        hi_val = (1 << b_hi) - 1
        bin_primes = []
        while len(bin_primes) < count:
            cand = rng.randrange(lo_val | 1, hi_val + 1, 2)
            if cand not in seen and is_prime(cand):
                seen.add(cand)
                bin_primes.append(cand)
        bin_primes.sort()
        bt0 = time.time()
        for r in bin_primes:
            rec = sieve_hasse(r)
            rec["bin"] = name
            rows.append(rec)
        print(f"Bin {name}: {count} primes sieved in {time.time()-bt0:.2f}s, "
              f"Bmin min/med/max = {min(x['Bmin'] for x in rows[-count:])}/"
              f"{sorted(x['Bmin'] for x in rows[-count:])[count//2]}/"
              f"{max(x['Bmin'] for x in rows[-count:])}")

    # Safe primes: r = 2q + 1 with r, q prime and P+(r+1) > r^0.4
    safe_rows = []
    safe_seen = set()
    for name, b_lo, b_hi, _ in BINS:
        lo_q = 1 << (b_lo - 2)
        hi_q = ((1 << b_hi) - 2) // 2
        found = []
        while len(found) < SAFE_PER_BIN:
            q = rng.randrange(lo_q | 1, hi_q + 1, 2)
            r = 2 * q + 1
            if r.bit_length() < b_lo or r.bit_length() > b_hi:
                continue
            if r in safe_seen or not is_prime(q) or not is_prime(r):
                continue
            pp_rp1 = pplus(r + 1)
            if pp_rp1 > r ** 0.4:
                safe_seen.add(r)
                found.append((r, q, pp_rp1))
        found.sort()
        for r, q, pp_rp1 in found:
            rec = sieve_hasse(r)
            rec["bin"] = name
            rec["q"] = q
            rec["pplus_rp1"] = pp_rp1
            safe_rows.append(rec)
    print(f"Safe primes ({len(safe_rows)}): Bmin min/med/max = "
          f"{min(x['Bmin'] for x in safe_rows)}/"
          f"{sorted(x['Bmin'] for x in safe_rows)[len(safe_rows)//2]}/"
          f"{max(x['Bmin'] for x in safe_rows)}")

    out = {"seed": SEED, "grid": GRID, "rows": rows, "safe": safe_rows}
    (OUT_DIR / "census_raw.json").write_text(json.dumps(out))
    print(f"Done Step 1 in {time.time()-t0:.2f}s -> census_raw.json")


if __name__ == "__main__":
    main()

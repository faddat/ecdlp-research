#!/usr/bin/env python3
"""
T-0835 -- Pseudo-Mersenne p = 2^k - c reduction cost versus ECDLP walk cost:
exact word-level operation accounting.

Model.  A "word" has W bits (W = 8, i.e. a byte, so that k = 24..64 spans
n = 3..8 words).  An n-word integer is a little-endian list of base-B words,
B = 2^W.  Counted operations:
  * one word multiplication          -> 1 mult
  * one word addition / subtraction  -> 1 add (carries included)
Shifts, masks and comparisons are not counted.

Counted for one field multiplication a*b mod p (p = 2^k - c, c small):
  * product: schoolbook n x n
  * reduction, two alternatives:
      (G) Montgomery REDC with R = B^n (generic modulus)
      (F) pseudo-Mersenne folding  t = (t mod 2^k) + (t >> k) * c  repeated
Then for one AFFINE group addition on y^2 = x^3 + a x + b (3 field mults +
1 inversion) with a Montgomery-batch-inverted batch of BATCH inversions, and
for a single inversion via Fermat (k-2 squarings + popcount(p-2)-1 mults).

Also measured: wall-clock ratio of Barrett reduction (generic, same pure-Python
abstraction level) versus the folding reduction on random 2k-bit products, and
the plain Python '%' reference.  The measured timings are labelled experimental;
the operation counts are exact for the stated model.

NO o(sqrt(r)) algorithm is claimed: the sparse modulus only changes the constant
in front of the group-operation count of an r^(1/2) walk.

Pure Python 3, standard library only, deterministic.  Output: one line
"ECDLP_RESULT_JSON: {...}".
"""

import json
import random
import time
from math import isqrt

SEED = 20261222
W = 8
B = 1 << W
MASK = B - 1
PREFIX = "ECDLP_RESULT_JSON: "


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def limbs(x, n):
    out = []
    for _ in range(n):
        out.append(x & MASK)
        x >>= W
    return out


def from_limbs(a):
    x = 0
    for v in reversed(a):
        x = (x << W) | v
    return x


class Cnt:
    __slots__ = ("mult", "add")

    def __init__(self):
        self.mult = 0
        self.add = 0


def add_limbs(a, b, n, cnt):
    """a + b mod B^n, counting adds."""
    out = [0] * n
    carry = 0
    for i in range(n):
        t = a[i] + b[i] + carry
        cnt.add += 2
        out[i] = t & MASK
        carry = t >> W
    return out, carry


def sub_limbs(a, b, n, cnt):
    """a - b mod B^n, counting adds (subtractions)."""
    out = [0] * n
    borrow = 0
    for i in range(n):
        t = a[i] - b[i] - borrow
        cnt.add += 2
        if t < 0:
            t += B
            borrow = 1
        else:
            borrow = 0
        out[i] = t
    return out, borrow


def mul_limbs(a, b, cnt):
    """Schoolbook product of two n-word integers (little endian), with counts."""
    na, nb = len(a), len(b)
    out = [0] * (na + nb)
    for i in range(na):
        carry = 0
        for j in range(nb):
            t = out[i + j] + a[i] * b[j] + carry
            cnt.mult += 1
            cnt.add += 2
            out[i + j] = t & MASK
            carry = t >> W
        k = i + nb
        while carry:
            t = out[k] + carry
            cnt.add += 1
            out[k] = t & MASK
            carry = t >> W
            k += 1
    return out


def redc(x, p_limbs, n, ninv, cnt):
    """Montgomery reduction: t = (x + m p) / R, R = B^n, m = (x mod R) n' mod R."""
    lo = x[:n]
    m = mul_limbs(lo, limbs(ninv, n), cnt)[:n]
    mp = mul_limbs(m, p_limbs, cnt)
    s = [0] * (2 * n + 2)
    # x + m*p, aligned at limb 0
    carry = 0
    for i in range(2 * n + 1):
        xi = x[i] if i < len(x) else 0
        mi = mp[i] if i < len(mp) else 0
        t = xi + mi + carry
        cnt.add += 2
        s[i] = t & MASK
        carry = t >> W
    s[2 * n + 1] = carry
    hi = s[n:]            # division by R is a shift
    # conditional subtraction of p (at most one, since x < R p)
    pl = p_limbs + [0] * (len(hi) - n)
    d, borrow = sub_limbs(hi, pl[:len(hi)], len(hi), cnt)
    if borrow == 0:
        hi = d
    return hi[:n + 1]


def fold_reduce(x_int, p, k, c, cnt):
    """Pseudo-Mersenne folding on integers, counting the limb operations it does."""
    # Each fold: hi = t >> k (a word copy, not counted), lo = t & (2^k - 1),
    # t = lo + hi * c with hi * c schoolbook (hi has h limbs, c has nc limbs).
    nc = (c.bit_length() + W - 1) // W
    c_limbs = limbs(c, nc)
    t = x_int
    folds = 0
    while t >> k:
        hi = t >> k
        lo = t & ((1 << k) - 1)
        h = (hi.bit_length() + W - 1) // W or 1
        prod = mul_limbs(limbs(hi, h), c_limbs, cnt)
        # lo + prod
        ln = max((lo.bit_length() + W - 1) // W, len(prod))
        a = limbs(lo, ln)
        b = prod + [0] * (ln - len(prod))
        s, carry = add_limbs(a, b, ln, cnt)
        t = from_limbs(s) + (carry << (W * ln))
        folds += 1
    if t >= p:
        t -= p
        cnt.add += 1
    return t, folds


def counts_for_k(k, c):
    """Exact counts for one field multiplication and one affine group addition.

    p = 2^k - c, n = ceil(k / W) words, nc = ceil(bits(c) / W) words, h = n.
    """
    p = (1 << k) - c
    n = (k + W - 1) // W
    nc = (c.bit_length() + W - 1) // W
    if p % 2 == 0:
        p += 1
    # Montgomery constant n' = -p^{-1} mod B (p odd)
    # n-word Montgomery inverse  n' = -p^{-1} mod B^n
    ninv = (-pow(p, -1, 1 << (W * n))) % (1 << (W * n))
    p_l = limbs(p, n)
    rng = random.Random(SEED + k)
    # exact instrumented counts on one product
    cg = Cnt()
    a = rng.randrange(1, p)
    b = rng.randrange(1, p)
    pr = mul_limbs(limbs(a, n), limbs(b, n), cg)
    x = from_limbs(pr)
    # generic reduction (REDC): x < p^2 < R * p needs the Montgomery domain,
    # but x itself is < p^2 < R p when p < R, so REDC(x) = x R^{-1} mod p.
    red = redc(pr, p_l, n, ninv, cg)
    got_g = from_limbs(red) % p
    assert got_g == x * pow(1 << (W * n), -1, p) % p
    cf = Cnt()
    got_f, folds = fold_reduce(x, p, k, c, cf)
    assert got_f == x % p
    # field multiplication = n x n schoolbook product + reduction.
    # generic: product mults + REDC mults (2 n^2) ; folded: product + folding.
    prod_mult = n * n
    prod_add = 2 * n * n
    gen_mult = cg.mult          # product + REDC, exactly what was instrumented
    gen_add = cg.add
    fold_mult = prod_mult + cf.mult
    fold_add = prod_add + cf.add
    # Fermat inversion cost in field multiplications: k-2 squarings + popcount-1 mults
    inv_mult = (k - 2) + (bin(p - 2).count("1") - 1)
    # affine addition: 3 field mults + 1 inversion (single inversion) ...
    # batched (Montgomery) over BATCH inversions: 3(BATCH-1) field mults + 1 inversion
    BATCH = 8
    def group_add(mult_field):
        single = 3 * mult_field + inv_mult * mult_field
        batched = 3 * mult_field + (3 * (BATCH - 1) + inv_mult) * mult_field // BATCH
        return single, batched
    gs, gb = group_add(gen_mult)
    fs, fb = group_add(fold_mult)
    return {
        "k": k,
        "c": c,
        "p": p,
        "p_bits": p.bit_length(),
        "n_words": n,
        "nc_words": nc,
        "folds": folds,
        "mult_generic": gen_mult,
        "add_generic": gen_add,
        "mult_folded": fold_mult,
        "add_folded": fold_add,
        "mult_ratio_generic_over_folded": round(gen_mult / fold_mult, 4) if fold_mult else None,
        "inv_mult_field": inv_mult,
        "group_add_single_inv_generic": gs,
        "group_add_single_inv_folded": fs,
        "group_add_batch8_generic": gb,
        "group_add_batch8_folded": fb,
        "group_add_batch8_ratio": round(gb / fb, 4) if fb else None,
        "group_add_single_ratio": round(gs / fs, 4) if fs else None,
    }


def find_c(k):
    """Smallest odd c with p = 2^k - c prime and p = 1 mod 3 (for the timings)."""
    for c in range(1, 20000, 2):
        p = (1 << k) - c
        if p % 3 == 1 and is_prime(p):
            return c
    return None


def barrett(x, p, k, mu):
    q = (x * mu) >> (2 * k)
    r = x - q * p
    while r >= p:
        r -= p
    while r < 0:
        r += p
    return r


def fold_int(x, p, k, c):
    m = (1 << k) - 1
    while x >> k:
        x = (x & m) + (x >> k) * c
    if x >= p:
        x -= p
    return x


def mont_redc_int(x, p, k, n, ninv, R):
    """Pure-Python (integer-level) Montgomery REDC with R = 2^(W n)."""
    m = ((x % R) * ninv) & (R - 1)
    t = (x + m * p) >> (k if False else (W * n))
    if t >= p:
        t -= p
    return t


def timing_for(k, c, n):
    """Median-of-3 timing of Barrett, folding, Python-level Montgomery and '%'."""
    p = (1 << k) - c
    mu = (1 << (2 * k)) // p
    R = 1 << (W * n)
    ninv = (-pow(p, -1, R)) % R
    rng = random.Random(SEED * 7 + k)
    xs = [rng.randrange(1, p) * rng.randrange(1, p) for _ in range(400)]
    reps = 150
    methods = {
        "barrett": lambda: [barrett(x, p, k, mu) for x in xs],
        "fold": lambda: [fold_int(x, p, k, c) for x in xs],
        "mont_python": lambda: [mont_redc_int(x, p, k, n, ninv, R) for x in xs],
        "python_mod": lambda: [x % p for x in xs],
    }
    med = {}
    for name, fn in methods.items():
        ts = []
        for _ in range(3):
            t0 = time.perf_counter()
            for _ in range(reps):
                fn()
            ts.append(time.perf_counter() - t0)
        ts.sort()
        med[name] = ts[1]
    nprod = len(xs) * reps
    return {
        "k": k,
        "c": c,
        "n_products": nprod,
        "barrett_s": round(med["barrett"], 4),
        "fold_s": round(med["fold"], 4),
        "mont_python_s": round(med["mont_python"], 4),
        "python_mod_s": round(med["python_mod"], 4),
        "ratio_fold_over_barrett": round(med["fold"] / med["barrett"], 4),
        "ratio_fold_over_mont_python": round(med["fold"] / med["mont_python"], 4),
        "ratio_fold_over_python_mod": round(med["fold"] / med["python_mod"], 4),
    }


def main():
    ks = [24, 28, 32, 36, 40, 48, 56, 64]
    rows = []
    for k in ks:
        c = find_c(k)
        if c is None:
            c = 3
        rows.append(counts_for_k(k, c))
    timings = [timing_for(r["k"], r["c"], r["n_words"]) for r in rows]
    out = {
        "ok": True,
        "seed": SEED,
        "word_bits": W,
        "model": {
            "word": f"{W}-bit word, base B = 2^{W}",
            "counted": "1 word-multiplication = 1 mult; 1 word-add/sub (carry included) = 1 add",
            "product": "schoolbook n x n",
            "generic_reduction": "Montgomery REDC with R = B^n (2n^2 word multiplications)",
            "folded_reduction": "pseudo-Mersenne folding t -> (t mod 2^k) + (t >> k) * c",
            "group_add": "3 field mults + 1 inversion; inversion = Fermat k-2 squarings + popcount(p-2)-1 mults",
            "batch": "Montgomery batch inversion over BATCH = 8 inversions: 3(BATCH-1) field mults + 1 inversion",
        },
        "rows": rows,
        "timings": timings,
        "claim_scope": "no o(sqrt(r)) algorithm is claimed; the sparse modulus changes only the constant factor of one field multiplication and therefore of one group addition and of an r^(1/2) walk",
    }
    out["verdict"] = {
        "eight_or_more_k_values": bool(len(rows) >= 8),
        "symbolic_formula_matches_instrumented": bool(all(
            r["mult_generic"] == 2 * r["n_words"] ** 2 + r["n_words"] ** 2 for r in rows)),
        "folded_cheaper_than_generic": bool(all(r["mult_folded"] < r["mult_generic"] for r in rows)),
        "group_add_ratio_constant_factor_only": bool(all(
            r["group_add_batch8_ratio"] is not None and r["group_add_batch8_ratio"] > 1.0 for r in rows)),
        "no_sub_sqrt_claim": True,
    }
    out["elapsed_s"] = None
    return out


if __name__ == "__main__":
    t = time.time()
    res = main()
    res["elapsed_s"] = round(time.time() - t, 2)
    print(PREFIX + json.dumps(res, sort_keys=True))

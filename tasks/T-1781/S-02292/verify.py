# R43.1 exact ANF census for log_P as a Boolean function (T-1781).
# Self-contained: generates certified prime-order instances deterministically,
# tabulates log_P exactly, computes ANF degree/density/influence per output
# bit, and prints a compact JSON summary on the final stdout line.
# Encoding: input = k bits of x(Q) (bit i = (x>>i)&1) plus sign bit
# s = 1 iff y(Q) > (p-1)/2, as variable k. Index = x + (s<<k).
# Zero extension off the curve; identity Q=O (n=0) is not encoded.
import json
import random
import statistics

import numpy as np

SEED = 20261219
KS = [12, 14, 16]
PER_CELL = 5


def is_prime(n):
    if n < 2:
        return False
    for q in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in [2, 3, 5, 7, 11, 13]:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def count_points(p, a, b):
    # #E(F_p) = p + 1 + sum_x legendre(x^3 + a x + b), vectorized Euler test.
    x = np.arange(p, dtype=np.int64)
    v = (x * x % p * x + a * x + b) % p
    res = np.ones(p, dtype=np.int64)
    base = v.copy()
    e = (p - 1) // 2
    while e:
        if e & 1:
            res = res * base % p
        base = base * base % p
        e >>= 1
    leg = np.where(v == 0, 0, np.where(res == 1, 1, -1))
    return int(p + 1 + leg.sum())


def primitive_root(p):
    n, fac, d = p - 1, set(), 2
    while d * d <= n:
        if n % d == 0:
            fac.add(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fac.add(n)
    g = 2
    while any(pow(g, (p - 1) // q, p) == 1 for q in fac):
        g += 1
    return g


def j0_prime_twist(p):
    g = primitive_root(p)
    for i in range(6):
        b = pow(g, i, p)
        r = count_points(p, 0, b)
        if is_prime(r):
            return b, r
    return None


def sqrt_mod(v, p):
    if v == 0:
        return 0
    if pow(v, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(v, (p + 1) // 4, p)
    # Tonelli-Shanks
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(v, q, p), pow(v, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 1, t * t % p
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, bb * bb % p, t * bb * bb % p, r * bb % p
    return r


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return x3, (lam * (x1 - x3) - y1) % p


def mul(n, P, p, a):
    R = None
    while n:
        if n & 1:
            R = add(R, P, p, a)
        P = add(P, P, p, a)
        n >>= 1
    return R


def find_generator(p, a, b, r, rng):
    for _ in range(10000):
        x = rng.randrange(p)
        y = sqrt_mod((x * x * x + a * x + b) % p, p)
        if y is None or y == 0:
            continue
        P = (x, y)
        assert mul(r, P, p, a) is None
        return P
    raise RuntimeError("no generator found")


def anf_stats(truth):
    # truth: uint8 array shape (2^m, out_bits). Exact Mobius transform.
    m = int(round(np.log2(truth.shape[0])))
    anf = truth.copy()
    step = 1
    for _ in range(m):
        anf = anf.reshape(-1, 2, step, truth.shape[1])
        anf[:, 1] ^= anf[:, 0]
        anf = anf.reshape(truth.shape)
        step *= 2
    masks = np.arange(truth.shape[0], dtype=np.int64)
    pop = np.zeros(truth.shape[0], dtype=np.int64)
    mm = masks.copy()
    while mm.any():
        pop += mm & 1
        mm >>= 1
    degrees, densities = [], []
    for j in range(truth.shape[1]):
        col = anf[:, j].astype(bool)
        degrees.append(int(pop[col].max()) if col.any() else 0)
        densities.append(float(col.mean()))
    # Total influence per output bit over the uniform input cube.
    cube = truth.reshape([2] * m + [truth.shape[1]])
    influences = []
    for j in range(truth.shape[1]):
        total = 0.0
        for i in range(m):
            lo = np.take(cube, 0, axis=i)[..., j]
            hi = np.take(cube, 1, axis=i)[..., j]
            total += float((lo != hi).mean())
        influences.append(total)
    return degrees, densities, influences


def curve_truth(k, p, a, b, r, P):
    truth = np.zeros((1 << (k + 1), k), dtype=np.uint8)
    Q = None
    seen = 0
    for n in range(1, r):
        Q = add(Q, P, p, a)
        assert Q is not None
        x, y = Q
        idx = x + ((1 << k) if y > (p - 1) // 2 else 0)
        assert not truth[idx].any(), "encoding collision"
        for j in range(k):
            truth[idx, j] = (n >> j) & 1
        seen += 1
    assert seen == r - 1
    assert add(Q, P, p, a) is None
    return truth


def summarize_instance(cell, k, meta, truth):
    degrees, densities, influences = anf_stats(truth)
    return {
        "cell": cell, "k": k, **meta,
        "degrees": degrees,
        "densities": [round(d, 6) for d in densities],
        "influences": [round(v, 6) for v in influences],
        "max_degree": max(degrees),
        "median_density": round(statistics.median(densities), 6),
        "mean_density": round(statistics.mean(densities), 6),
        "median_influence": round(statistics.median(influences), 6),
    }


def main():
    instances = []
    for k in KS:
        rng = random.Random(SEED + k)
        # Main cell: j=0, pseudo-Mersenne p=2^k-c, c ascending (c=3 mod 6
        # gives p=1 mod 3), first PER_CELL primes with a prime-order twist.
        pseudo = []
        c = 3
        while len(pseudo) < PER_CELL:
            p = (1 << k) - c
            if is_prime(p):
                t = j0_prime_twist(p)
                if t:
                    pseudo.append((c, p, t[0], t[1]))
            c += 6
            assert c < 100000
        # Control (i): j=0, random prime same bit length, dense c.
        random_primes, seen_p = [], set()
        while len(random_primes) < PER_CELL:
            p = rng.randrange((1 << k) - (1 << (k - 3)), 1 << k) | 1
            if p in seen_p or p % 3 != 1 or not is_prime(p):
                continue
            if (1 << k) - p < (1 << (k - 4)):
                continue
            t = j0_prime_twist(p)
            if t:
                seen_p.add(p)
                random_primes.append((p, t[0], t[1]))
        cells = []
        for c, p, b, r in pseudo:
            cells.append(("j0_pseudo", p, 0, b, r, {"c": c}))
        for p, b, r in random_primes:
            cells.append(("j0_random_prime", p, 0, b, r, {"c": (1 << k) - p}))
        # Control (ii): a!=0 on the same pseudo-Mersenne primes.
        for c, p, _b, _r in pseudo:
            while True:
                a = rng.randrange(1, p)
                b = rng.randrange(1, p)
                if (4 * a ** 3 + 27 * b * b) % p == 0:
                    continue
                r = count_points(p, a, b)
                if is_prime(r):
                    break
            cells.append(("a_nonzero_pseudo", p, a, b, r, {"c": c}))
        main_rs = []
        for cell, p, a, b, r, extra in cells:
            assert is_prime(p) and is_prime(r)
            assert count_points(p, a, b) == r
            P = find_generator(p, a, b, r, rng)
            truth = curve_truth(k, p, a, b, r, P)
            # Verify a random tabulated entry by independent scalar mul.
            n_test = rng.randrange(1, r)
            Q = mul(n_test, P, p, a)
            idx = Q[0] + ((1 << k) if Q[1] > (p - 1) // 2 else 0)
            got = sum(int(truth[idx, j]) << j for j in range(k))
            assert got == n_test
            instances.append(summarize_instance(
                cell, k,
                {"p": p, "a": a, "b": b, "r": r, "P": list(P), **extra},
                truth))
            if cell == "j0_pseudo":
                main_rs.append(r)
        # Control (iii): random function, domain size matched to main cell.
        nrng = np.random.default_rng(SEED + 1000 + k)
        for r in main_rs:
            truth = np.zeros((1 << (k + 1), k), dtype=np.uint8)
            idx = nrng.choice(1 << (k + 1), size=r - 1, replace=False)
            vals = nrng.integers(1, 1 << k, size=r - 1)
            for j in range(k):
                truth[idx, j] = (vals >> j) & 1
            instances.append(summarize_instance(
                "random_function", k, {"r": int(r)}, truth))

    summary = {}
    for k in KS:
        for cell in ["j0_pseudo", "j0_random_prime", "a_nonzero_pseudo",
                     "random_function"]:
            rows = [x for x in instances if x["k"] == k and x["cell"] == cell]
            assert len(rows) == PER_CELL
            summary[f"k{k}_{cell}"] = {
                "instances": len(rows),
                "min_max_degree": min(x["max_degree"] for x in rows),
                "median_density": round(statistics.median(
                    [x["median_density"] for x in rows]), 6),
                "mean_density": round(statistics.mean(
                    [x["mean_density"] for x in rows]), 6),
                "median_influence": round(statistics.median(
                    [x["median_influence"] for x in rows]), 6),
            }
    with open("data.json", "w") as f:
        json.dump({"seed": SEED, "instances": instances,
                   "summary": summary}, f, indent=1)
    print(json.dumps({"seed": SEED, "summary": summary}, sort_keys=True))


if __name__ == "__main__":
    main()

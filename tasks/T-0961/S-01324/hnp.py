import math, random
def lll(B, delta=0.99, maxit=400000):
    """LLL on integer rows (Python ints) with floating-point Gram-Schmidt updated incrementally (Cohen 2.6.3 swap formulas),
    recomputed from scratch every 300 swaps; row operations are exact integers. Returns (basis, converged)."""
    n = len(B)
    def full():
        mu = [[0.0] * n for _ in range(n)]; bs = []; bn = []
        for i in range(n):
            v = [float(x) for x in B[i]]
            for j in range(i):
                mu[i][j] = sum(float(a) * b for a, b in zip(B[i], bs[j])) / bn[j] if bn[j] else 0.0
                v = [a - mu[i][j] * b for a, b in zip(v, bs[j])]
            bs.append(v); bn.append(sum(a * a for a in v))
        return mu, bn
    mu, bn = full(); k = 1; it = swaps = 0
    while k < n:
        it += 1
        if it > maxit: return B, False
        for j in range(k - 1, -1, -1):
            q = round(mu[k][j])
            if q:
                B[k] = [a - q * b for a, b in zip(B[k], B[j])]
                for l in range(j): mu[k][l] -= q * mu[j][l]
                mu[k][j] -= q
        if bn[k] >= (delta - mu[k][k - 1] ** 2) * bn[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]; swaps += 1
            if swaps % 300 == 0:
                mu, bn = full()
            else:
                m_ = mu[k][k - 1]; Bp = bn[k] + m_ * m_ * bn[k - 1]
                mu[k][k - 1] = m_ * bn[k - 1] / Bp; bn[k] = bn[k - 1] * bn[k] / Bp; bn[k - 1] = Bp
                for j in range(k - 1): mu[k - 1][j], mu[k][j] = mu[k][j], mu[k - 1][j]
                for i in range(k + 1, n):
                    t = mu[i][k]; mu[i][k] = mu[i][k - 1] - m_ * t; mu[i][k - 1] = t + mu[k][k - 1] * mu[i][k]
            k = max(k - 1, 1)
    return B, True
def instance(r, l, m, rng):
    d = rng.randrange(1, r); ts = [rng.randrange(1, r) for _ in range(m)]
    a = [(t * d % r) * (1 << l) // r for t in ts]
    return d, ts, a
def attack(r, l, ts, a):
    m = len(ts); S = 1 << (l + 1)
    cs = [((2 * ai + 1) * r) // (1 << (l + 1)) for ai in a]
    B = []
    for i in range(m):
        row = [0] * (m + 2); row[i] = S * r; B.append(row)
    B.append([S * t for t in ts] + [1, 0]); B.append([-S * c for c in cs] + [0, r])
    R, ok = lll([row[:] for row in B])
    half = r >> (l + 1)
    for row in R:
        if abs(row[m + 1]) == r:
            d = row[m] if row[m + 1] == r else -row[m]
            d %= r
            if d and all(abs(((t * d) % r) - c) <= half + 1 or abs(((t * d) % r) - c) >= r - half - 1 for t, c in zip(ts, cs)): return d
    return None
if __name__ == "__main__":
    import time
    rng = random.Random(1)
    from sympy import nextprime

import math
LIM = 1 << 22
def spf_sieve(n):
    spf = list(range(n + 1))
    for i in range(2, math.isqrt(n) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j: spf[j] = i
    return spf
def factor(n, spf):
    f = {}
    while n > 1:
        q = spf[n]; f[q] = f.get(q, 0) + 1; n //= q
    return f
def order_mod(a, r, spf):
    """multiplicative order of a mod prime r (a not 0 mod r)"""
    o = r - 1
    for q in factor(r - 1, spf):
        while o % q == 0 and pow(a, o // q, r) == 1: o //= q
    return o
def xy(p):
    g = 2
    while True:
        w = pow(g, (p - 1) // 3, p)
        if w != 1: break
        g += 1
    s0 = (2 * w + 1) % p
    for s in (s0, p - s0):
        a, b = p, s
        while b * b > p: a, b = b, a % b
        y2, rem = divmod(p - b * b, 3)
        if rem == 0:
            y = math.isqrt(y2)
            if y * y == y2 and b * b + 3 * y * y == p: return b, y
    raise ValueError(p)
def j0_census(lim=LIM):
    spf = spf_sieve(lim + 8200)
    out = []   # (p, t, v, r, k)
    for p in range(7, lim):
        if p % 3 != 1 or spf[p] != p: continue
        x, y = xy(p)
        for t in sorted({2 * x, -2 * x, x + 3 * y, -(x + 3 * y), x - 3 * y, -(x - 3 * y)}):
            r = p + 1 - t
            if spf[r] != r or r == p: continue
            v2, rem = divmod(4 * p - t * t, 3); v = math.isqrt(v2); assert rem == 0 and v * v == v2
            # exact congruences: p = t - 1 (mod r); (t-2)^2 = -3 v^2 (mod r)
            assert (p - (t - 1)) % r == 0 and ((t - 2) ** 2 + 3 * v * v) % r == 0
            out.append((p, t, v, r, order_mod(p % r, r, spf)))
    return out, spf
def wilson(k, n, z=1.96):
    if n == 0: return (0.0, 0.0)
    ph = k / n; d = 1 + z * z / n; c = ph + z * z / (2 * n); w = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n))
    return ((c - w) / d, (c + w) / d)
def phi_ratio(r, spf):
    x = 1.0
    for q in factor(r - 1, spf): x *= (1 - 1 / q)
    return x
def stats(rows, spf):
    """rows: list of (r, k, qr) -> dict of summary statistics with Wilson intervals"""
    n = len(rows); ks = sorted(k / r for r, k, qr in rows)
    prim = sum(1 for r, k, qr in rows if k == r - 1); small = sum(1 for r, k, qr in rows if k < math.sqrt(r)); qrn = sum(1 for r, k, qr in rows if qr)
    pred = sum(phi_ratio(r, spf) for r, k, qr in rows) / n
    return dict(n=n, median=ks[n // 2], q10=ks[n // 10], q90=ks[(9 * n) // 10], prim=prim / n, prim_ci=wilson(prim, n), prim_pred=pred,
                small=small / n, small_ci=wilson(small, n), qr=qrn / n, qr_ci=wilson(qrn, n))

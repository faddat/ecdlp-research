import math, json, time
LIM = 1 << 22
def sieve(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(n) + 1):
        if s[i]: s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return s
def xy(p):
    """p = x^2 + 3 y^2 (x, y > 0) by Cornacchia with s^2 = -3 mod p from a cube root of unity"""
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
def traces(p):
    x, y = xy(p)
    return sorted({2 * x, -2 * x, x + 3 * y, -(x + 3 * y), x - 3 * y, -(x - 3 * y)})
def run(lim=LIM):
    C_Q = local_factor(10000)
    S = sieve(lim + 8200)
    rows = []   # per dyadic range k: [primes, twists, prime, h2, h3, h4, h6, p_with_prime]
    D = {}; SL = {}; SG = {}
    for p in range(7, lim):
        if p % 3 != 1 or not S[p]: continue
        k = p.bit_length() - 1
        d = D.setdefault(k, [0] * 8); d[0] += 1; d[1] += 6
        anyp = 0; sl = 0.0; pg = 1.0
        for t in traces(p):
            N = p + 1 - t; sl += 1 / math.log(N)
            if S[N]: d[2] += 1; anyp = 1
            else:
                for i, h in enumerate((2, 3, 4, 6)):
                    if N % h == 0 and S[N // h]: d[3 + i] += 1; break
        d[7] += anyp
        SL[k] = SL.get(k, 0.0) + sl
        # three twists with 3 not dividing the order: (ignoring all other correlations) independence estimate of 'at least one prime'
        good = [p + 1 - t for t in traces(p) if (p + 1 - t) % 3 != 0]
        pg = 1.0
        for N in good: pg *= (1 - min(1.0, 2.0 * C_Q / math.log(N)))
        SG[k] = SG.get(k, 0.0) + (1 - pg)
    return D, SL, SG
def local_factor(Q):
    """prod over primes q <= Q of P(q does not divide N) / (1 - 1/q) for a uniformly random twist order"""
    C = 1.0
    for q in range(2, Q + 1):
        if any(q % r == 0 for r in range(2, math.isqrt(q) + 1)): continue
        if q == 3: pnd = 0.5
        elif q % 3 == 2: pnd = 1 - 1 / (q * q - 1)
        else: pnd = 1 - (2 / (q - 1) - 1 / (q - 1) ** 2)
        C *= pnd / (1 - 1 / q)
    return C
def poisson_ci(k, z=1.96):
    return max(0.0, (math.sqrt(k) - z / 2) ** 2), (math.sqrt(k) + z / 2) ** 2 + 1e-12 if k else (0.0, 3.69)

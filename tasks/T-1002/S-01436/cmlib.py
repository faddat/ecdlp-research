import math, random

SMALL = 1 << 16

def small_primes(n=SMALL):
    s = bytearray([1]) * (n + 1); s[0:2] = b'\x00\x00'
    for i in range(2, math.isqrt(n) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]

def is_prime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def rho(n):
    if n % 2 == 0: return 2
    c = 1
    while True:
        x = y = 2; d = 1
        while d == 1:
            x = (x * x + c) % n; y = (y * y + c) % n; y = (y * y + c) % n
            d = math.gcd(abs(x - y), n)
        if d != n: return d
        c += 1

def factor_big(n, out):
    if n == 1: return
    if is_prime(n): out.append(n); return
    d = rho(n); factor_big(d, out); factor_big(n // d, out)

def factorize(n, PR):
    f = {}
    for p in PR:
        if p * p > n: break
        if n % p == 0:
            e = 0
            while n % p == 0: n //= p; e += 1
            f[p] = e
    if n > 1:
        out = []; factor_big(n, out)
        for q in out: f[q] = f.get(q, 0) + 1
    return f

def pplus(n, PR):
    return max(factorize(n, PR)) if n > 1 else 1

def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3: return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, R = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt * tt % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, R = i, b * b % p, t * b * b % p, R * b % p
    return R

def cornacchia4(r, D):
    """Solve t^2 + D*v^2 = 4r with D>0 (D = -disc); return (t, v) or None. D = 0,3 mod 4."""
    x0 = sqrt_mod(-D, r)
    if x0 is None: return None
    # need x with x^2 = -D mod 4r and x = D mod 2 (x^2 = -D mod 4 -> x = D mod 2)
    if (x0 - D) % 2: x0 = r - x0
    a, b = 2 * r, x0
    lim = math.isqrt(4 * r)
    while b > lim: a, b = b, a % b
    rest = 4 * r - b * b
    if rest <= 0 or rest % D: return None
    v2 = rest // D; v = math.isqrt(v2)
    if v * v != v2: return None
    return b, v

def fundamental_table(h_file, dmax):
    hs = {}
    for line in open(h_file):
        n, h = line.split(); n = int(n); h = int(h)
        if n <= dmax: hs[n] = h
    sf = bytearray([1]) * (dmax + 1)
    for p in range(2, math.isqrt(dmax) + 1):
        pp = p * p
        sf[pp::pp] = bytearray(len(sf[pp::pp]))
    fund = []
    for n, h in hs.items():
        if n % 4 == 3 and sf[n]: fund.append((n, h))
        elif n % 4 == 0 and (n // 4) % 4 in (1, 2) and sf[n // 4]: fund.append((n, h))
    fund.sort()
    return fund

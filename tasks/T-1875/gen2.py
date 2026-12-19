#!/usr/bin/env python3
"""T-1875 curve supply v2: one fresh CM prime per curve.

Per curve:
  1. random prime p = 1 mod 3 in [2^(bits-1), 2^bits)
  2. Cornacchia: 4p = A^2 + 3B^2; sextic twist traces +/-A, +/- (A+3B)/2, +/- (A-3B)/2
  3. keep traces with r = p+1-t prime, r > 4 sqrt(p) (cofactor 1), r = bits long, 3 | r-1
  4. beta = primitive cube root of unity mod p; lambda = primitive cube root of unity mod r
  5. find the sextic coset i whose curve y^2 = x^3 + g^i has order r:
     a random point P on it must satisfy [r]P = O AND the CM pairing
     [lambda](beta*x, y) = (x, y)  (this certifies the (p, b, r, lambda, beta) tuple)
  6. b = g^i * u^6 mod p for random u (isomorphic copy of the certified class rep)

Certification recorded per curve and re-verified independently by verify_t1875.py.
"""
import json, math, random, sys


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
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


def isqrt(n):
    x = int(n ** 0.5) + 2
    while x * x > n:
        x -= 1
    return x


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, R = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m, c, t, R = i, bb * bb % p, t * bb % p * bb % p, R * bb % p
    return R


def eadd(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        l = 3 * x1 * x1 % p * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) % p * pow((x2 - x1) % p, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)


def emul(k, P, p):
    if k == 0:
        return None
    neg = k < 0
    k = abs(k)
    R = None
    A = P
    while k:
        if k & 1:
            R = eadd(R, A, p)
        A = eadd(A, A, p)
        k >>= 1
    if neg and R is not None:
        R = (R[0], (-R[1]) % p)
    return R


def cornacchia_3(p):
    m = 4 * p
    sp = sqrt_mod((-3) % p, p)
    if sp is None:
        return None
    x0 = sp if sp % 2 == 1 else sp + p
    if x0 * x0 % m != (-3) % m:
        return None
    a, b = m, x0
    while b * b > m // 2:
        a, b = b, a % b
    rem = m - b * b
    if rem < 0 or rem % 3 != 0:
        return None
    B = isqrt(rem // 3)
    if B > 0 and B * B == rem // 3:
        return (b, B)
    return None


def cube_root_unity(n):
    """primitive cube root of unity mod prime n with 3 | n-1."""
    h = 2
    while True:
        if pow(h, (n - 1) // 2, n) == n - 1 and pow(h, (n - 1) // 3, n) != 1:
            return pow(h, (n - 1) // 3, n)
        h += 1


def random_point(b, p, rng):
    for _ in range(100):
        x = rng.randrange(0, p)
        w = (x * x % p * x + b) % p
        y = sqrt_mod(w, p)
        if y is not None:
            return (x, y)
    return None


def gen(bits, count, seed):
    rng = random.Random(seed)
    out = []
    tried_primes = 0
    while len(out) < count:
        # 1. prime p = 1 mod 3
        p = 0
        while True:
            p = rng.randrange(1 << (bits - 1), 1 << bits) | 1
            if p % 3 == 1 and is_prime(p):
                break
        tried_primes += 1
        # 2. CM representation
        ab = cornacchia_3(p)
        if ab is None:
            continue
        A, B = ab
        cands = set()
        for num in (A, -A, A + 3 * B, -A - 3 * B, A - 3 * B, -A + 3 * B):
            if num % 2 == 0:
                cands.add(num // 2)
        good = [t for t in cands
                if abs(t) <= 2 * isqrt(p)
                and is_prime(p + 1 - t)
                and (p + 1 - t) > 4 * isqrt(p)
                and (p + 1 - t).bit_length() == bits
                and (p + 1 - t - 1) % 3 == 0]
        if not good:
            continue
        t = good[rng.randrange(len(good))]
        r = p + 1 - t
        # 4. roots of unity
        beta = None
        g = 2
        while beta is None:
            cand = pow(g, (p - 1) // 3, p)
            if cand != 1 and pow(cand, 3, p) == 1:
                beta = cand
            g += 1
        assert pow(beta, 3, p) == 1 and beta != 1
        lam = cube_root_unity(r)
        assert (lam * lam + lam + 1) % r == 0
        # pick the root that actually realizes phi(x,y) = (beta*x, y):
        # the other root lambda^2 = -lambda-1 also satisfies the polynomial but
        # is the wrong automorphism direction
        if emul(lam, (beta * x % p, y), p) != (x % p, y % p):
            lam = (-lam - 1) % r
        # 5. find the coset i whose curve has order r
        found = None
        for i in range(6):
            b0 = pow(g, i, p)
            P = random_point(b0, p, rng)
            if P is None:
                continue
            if emul(r, P, p) is not None:
                continue
            P2 = emul(lam, (beta * P[0] % p, P[1]), p)
            if P2 != (P[0] % p, P[1] % p):
                continue
            found = (i, b0, P)
            break
        if found is None:
            continue
        i, b0, P = found
        # 6. random isomorphic b in the same class
        u = rng.randrange(2, p)
        b = b0 * pow(u, 6, p) % p
        P = random_point(b, p, rng)
        if P is None or emul(r, P, p) is not None:
            continue
        P2 = emul(lam, (beta * P[0] % p, P[1]), p)
        if P2 != (P[0] % p, P[1] % p):
            continue
        out.append({'p': p, 'b': b, 'r': r, 'beta': beta, 'lam': lam, 'P': list(P),
                    't': t, 'class': i})
    return out, {'tried_primes': tried_primes, 'bits': bits}


if __name__ == '__main__':
    bits = int(sys.argv[1])
    count = int(sys.argv[2])
    seed = int(sys.argv[3])
    cs, log = gen(bits, count, seed)
    print(json.dumps({'bits': bits, 'log': log, 'curves': cs}))

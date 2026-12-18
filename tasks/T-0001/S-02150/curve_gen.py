#!/usr/bin/env python3
"""Curve generation: count #E(F_p) by vectorized Legendre sums, find prime-order subgroup."""
import hashlib
import random

import numpy as np
import sympy


def count_points(p, a, b, chunk=1 << 21):
    """#E(F_p) for y^2 = x^3+ax+b mod p (p odd prime), via p+1+sum Legendre(f(x))."""
    total = 0
    e = (p - 1) // 2
    for start in range(0, int(p), chunk):
        x = np.arange(start, min(start + chunk, p), dtype=np.int64)
        f = (x * x % p * x + a * x + b) % p
        # vectorized modular exponentiation f^e mod p by squaring
        acc = np.ones_like(f)
        base = f % p
        ee = e
        while ee > 0:
            if ee & 1:
                acc = acc * base % p
            base = base * base % p
            ee >>= 1
        # Legendre symbol: +1 QR, -1 non-QR, 0 when f==0
        ls = np.where(f == 0, 0, np.where(acc == 1, 1, -1))
        total += int(ls.sum())
    return int(p) + 1 + total


class Pt:
    __slots__ = ("x", "y", "inf")

    def __init__(self, x=None, y=None, inf=False):
        self.x, self.y, self.inf = x, y, inf


def ec_add(P, Q, p, a):
    if P.inf: return Q
    if Q.inf: return P
    if P.x == Q.x and (P.y + Q.y) % p == 0:
        return Pt(inf=True)
    if P is Q or (P.x == Q.x and P.y == Q.y):
        lam = (3 * P.x * P.x + a) * pow(2 * P.y, -1, p) % p
    else:
        lam = (Q.y - P.y) * pow((Q.x - P.x) % p, -1, p) % p
    x = (lam * lam - P.x - Q.x) % p
    y = (lam * (P.x - x) - P.y) % p
    return Pt(x, y)


def ec_mul(k, P, p, a):
    R = Pt(inf=True)
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


def find_prime_order_curve(bits, seed):
    """Return (p,a,b,r,P,#E) with r prime, P of order r."""
    rng = random.Random(seed)
    tries = 0
    while True:
        tries += 1
        p = sympy.nextprime(rng.getrandbits(bits) | (1 << (bits - 1)))
        if p % 4 != 3:
            continue
        a = rng.randrange(1, int(p))
        b = rng.randrange(1, int(p))
        if (4 * a * a * a + 27 * b * b) % p == 0:
            continue
        n = count_points(p, a, b)
        fac = sympy.factorint(n)
        primes = [q for q, e in fac.items() if e == 1 or True]
        for q in sorted(fac, reverse=True):
            if not sympy.isprime(q):
                continue
            # require a large prime factor r so sqrt(r) is near target size
            if q < (1 << (bits - 3)):
                continue
            h = n // q
            if h == 0:
                continue
            # find point of order q
            for _ in range(200):
                x = rng.randrange(0, int(p))
                rhs = (x * x % p * x + a * x + b) % p
                if pow(rhs, (p - 1) // 2, p) not in (1, 0):
                    continue
                y = pow(rhs, (p + 1) // 4, p) if p % 4 == 3 else None
                if y is None:
                    continue
                if (y * y - rhs) % p != 0:
                    continue
                R = Pt(x, y)
                P = ec_mul(h, R, p, a)
                if P.inf:
                    continue
                if ec_mul(q, P, p, a).inf:
                    return int(p), int(a), int(b), int(q), P, n, tries
        if tries > 60:
            raise RuntimeError("no suitable curve found")


def hash_jump(x, J=256):
    d = hashlib.sha256(int(x).to_bytes(64, "big")).digest()
    return int.from_bytes(d[:8], "big") % J


def is_dp(x, DB):
    if DB <= 0:
        return True
    return (int(x) & ((1 << DB) - 1)) == 0

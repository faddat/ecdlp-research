#!/usr/bin/env python3
"""T-0104 corollary: mu6-sector transversal census over primes r = 1 mod 3."""
import sys
sys.path.insert(0, "/Users/faddat/.zcode/workspace/1d78ada0-439f-4fcc-944f-f7b8c7fb305b")
import g6_clean as g
def isprime(n): return g.is_prime(n)
trans, nontrans = [], []
for r in range(7, 1200):
    if not isprime(r) or (r - 1) % 3: continue
    s3 = g.sqrt_mod((-3) % r, r); c0 = g.inv(2, r)
    lam = ((s3 - 1) * c0) % r
    m = 1
    while 3*m*m + 3*m + 1 < r: m += 1
    B = 3*m*m + 3*m + 1
    S = {(0, 0)}
    for i in range(1, m + 1):
        for j in range(0, i): S.add((i, j))
    Sv = set((i + j*lam) % r for (i, j) in S)
    multi = zero = 0
    for x in range(r):
        orb = set(); y = x
        for k in range(3):
            for sg in (1, -1): orb.add((sg*y) % r)
            y = (y*lam) % r
        inS = sum(1 for e in orb if e in Sv)
        if inS > 1: multi += 1
        if inS == 0: zero += 1
    (trans if multi == 0 and zero == 0 else nontrans).append(r)
print("transversal (r = 3m^2+3m+1 primes):", trans)
print("count:", len(trans), "nontrans:", len(nontrans))

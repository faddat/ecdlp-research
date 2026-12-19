#!/usr/bin/env python3
"""Fresh experiment for T-0001 (ECDLP complexity):

Measure group-operation counts of BSGS and Pollard rho on several
prime-order subgroups of small prime-field elliptic curves, confirming
Theta(sqrt(r)) scaling and calibrating constants. Pure own-code EC
arithmetic; no external dependencies.
"""
import json, math, random, time, sys
random.seed(20261219)

def inv(x, p): return pow(x, -1, p)

def ec_add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if P != Q:
        lam = (y2 - y1) * inv(x2 - x1, p) % p
    else:
        lam = (3 * x1 * x1 + a) * inv(2 * y1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def ec_mul(k, P, a, p):
    R = None; Q = P
    while k:
        if k & 1: R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p); k >>= 1
    return R

def group_order_bruteforce(a, b, p):
    # count points by brute force (small p only) using a bytearray QR sieve
    qr = bytearray(p)
    for i in range(1, p // 2 + 1):
        qr[i * i % p] = 1
    qr[0] = 1
    n = 1  # point at infinity
    for x in range(p):
        if qr[(x*x*x + a*x + b) % p]:
            rhs = (x*x*x + a*x + b) % p
            n += 2 if rhs != 0 else 1
    return n

def find_prime_subgroup(target_bits):
    lo = 1 << (target_bits - 1)
    while True:
        p = random.randrange(lo, 2*lo) | 1
        if not all(p % d for d in (3,5,7,11,13)): continue
        if not is_probable_prime(p): continue
        a = random.randrange(p); b = random.randrange(p)
        if (4*a*a*a + 27*b*b) % p == 0: continue
        n = group_order_bruteforce(a, b, p)
        m = n
        h = 1
        for d in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47):
            while m % d == 0: m //= d; h *= d
        if not is_probable_prime(m) or m < 1000 or m * 4 < p: continue
        # find a point of order m: multiply random point by cofactor h
        while True:
            x = random.randrange(p)
            rhs = (x*x*x + a*x + b) % p
            if pow(rhs, (p-1)//2, p) != 1: continue
            y = pow(rhs, (p+1)//4, p) if p % 4 == 3 else None
            if y is None or y*y % p != rhs: continue
            R = (x, y)
            P = ec_mul(h, R, a, p)
            if P is not None:
                return p, a, b, P, m

def is_probable_prime(n):
    if n < 2: return False
    for d in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % d == 0: return n == d
    d = n - 1; r = 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(r-1):
            x = x * x % n
            if x == n-1: break
        else: return False
    return True

opcount = [0]
def add(P, Q, a, p):
    opcount[0] += 1
    return ec_add(P, Q, a, p)

def bsgs(P, Q, a, p, r):
    m = math.isqrt(r - 1) + 1
    tbl = {}
    R = None
    for j in range(m):
        tbl[R] = j
        R = add(R, P, a, p)
    factor = ec_mul(m, P, a, p)  # counted via ec_mul separately
    gamma = Q; sol = None
    for i in range(m + 1):
        if gamma in tbl:
            sol = (tbl[gamma] - i * m) % r; break
        gamma = add(gamma, factor, a, p)
    return sol

def pollard_rho(P, Q, a, p, r):
    # r-adding walk with distinguished points (DP fraction 4/sqrt(r))
    W = 8
    mult = []
    for _ in range(W):
        k = random.randrange(1, r); l = random.randrange(1, r)
        mult.append((k, l, ec_add(ec_mul(k, P, a, p), ec_mul(l, Q, a, p), a, p)))
    dp_thresh = max(2, int(4 * p / math.sqrt(r)))  # DP fraction ~ 4/sqrt(r)
    seen = {}
    a1, b1 = random.randrange(r), random.randrange(r)
    x = ec_add(ec_mul(a1, P, a, p), ec_mul(b1, Q, a, p), a, p)
    limit = int(50 * math.sqrt(r))
    steps = 0
    while steps < limit:
        if x[0] < dp_thresh:  # distinguished point
            if x in seen:
                a0, b0 = seen[x]
                if b1 != b0:
                    return (a0 - a1) * pow((b1 - b0) % r, -1, r) % r
            seen[x] = (a1, b1)
        k, l, R = mult[x[0] % W]
        x = add(x, R, a, p); a1 = (a1 + k) % r; b1 = (b1 + l) % r
        steps += 1
    return None

def main():
    results = []
    for bits in (16, 18, 20, 22, 24):
        p, a, b, P, r = find_prime_subgroup(bits)
        n = random.randrange(1, r)
        Q = ec_mul(n, P, a, p)
        row = {"bits": bits, "p_bits": p.bit_length(), "r": r, "sqrt_r": math.isqrt(r)}
        opcount[0] = 0
        t0 = time.time()
        s = bsgs(P, Q, a, p, r)
        row["bsgs_ok"] = (s == n)
        row["bsgs_ops"] = opcount[0]
        row["bsgs_ops_over_sqrt_r"] = round(opcount[0] / math.sqrt(r), 3)
        opcount[0] = 0
        s2 = pollard_rho(P, Q, a, p, r)
        row["rho_ok"] = (s2 == n)
        row["rho_ops"] = opcount[0]
        row["rho_ops_over_sqrt_r"] = round(opcount[0] / math.sqrt(r), 3)
        row["time_s"] = round(time.time() - t0, 2)
        results.append(row)
        print(json.dumps(row), flush=True)
    print("FINAL:", json.dumps({"experiment": "sqrt_scaling_BSGS_rho", "results": results}))

if __name__ == "__main__":
    main()

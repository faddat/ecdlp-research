# Noisy least-significant-bit predictor -> discrete log reduction on toy prime-order curves (simulated predictor).
import random, json, math, time
from math import isqrt, comb
T0 = time.time()

def isprime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, k = n - 1, 0
    while d % 2 == 0: d //= 2; k += 1
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(q, d, n)
        if x in (1, n - 1): continue
        for _ in range(k - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def sqrt_mod(v, p):
    v %= p
    if v == 0: return 0
    if p % 4 == 3: return pow(v, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(v, q, p), pow(v, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2 * t2 % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r

def add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)

def mul(k, P, p):
    R = None
    while k:
        if k & 1: R = add(R, P, p)
        P = add(P, P, p); k >>= 1
    return R

def traces(p):
    x0 = sqrt_mod(-3 % p, p); a, c = p, x0; lim = isqrt(p)
    while c > lim: a, c = c, a % c
    v = isqrt((p - c * c) // 3)
    assert c * c + 3 * v * v == p
    ts = set()
    for s in (1, -1): ts.update([s * 2 * c, s * (c + 3 * v), s * (c - 3 * v)])
    return sorted(ts)

def make_curve(bits, rng):
    # j=0 curve y^2 = x^3 + b of prime order r (order among the six candidates, certified by [r]P = O)
    while True:
        p = rng.randrange(1 << (bits - 1), 1 << bits)
        if p % 3 != 1 or not isprime(p): continue
        cands = [p + 1 - t for t in traces(p) if isprime(p + 1 - t) and p + 1 - t > 1000]
        if not cands: continue
        for _ in range(40):
            b = rng.randrange(1, p); x = rng.randrange(p); v = (x ** 3 + b) % p
            if pow(v, (p - 1) // 2, p) != 1: continue
            P = (x, sqrt_mod(v, p))
            for r in cands:
                if mul(r, P, p) is None: return p, b, r, P

def tail_wrong(m, eps):
    # probability that a majority of m (odd) independent votes, each correct w.p. 1/2+eps, is wrong
    lp, lq = math.log(0.5 + eps), math.log(0.5 - eps)
    lg = math.lgamma
    tot = 0.0
    for k in range(0, m // 2 + 1):
        tot += math.exp(lg(m + 1) - lg(k + 1) - lg(m - k + 1) + k * lp + (m - k) * lq)
    return tot

def exact_success(m, eps, L):
    return (1 - tail_wrong(m, eps)) ** L

def m_for(eps, L, target):
    lo, hi = 0, 1                      # odd m = 2*i + 1, success is monotone in i
    while exact_success(2 * hi + 1, eps, L) < target: hi *= 2
    while lo < hi:
        mid = (lo + hi) // 2
        if exact_success(2 * mid + 1, eps, L) >= target: hi = mid
        else: lo = mid + 1
    return 2 * lo + 1

def recover_exponent(n, r, L, m, eps, rng, t):
    # reduction on exponents; the oracle sees e = log_P of the reduction's current point
    e = n; bits = []; inv2 = (r + 1) // 2
    for i in range(L):
        votes = 0
        for _ in range(m):
            s = rng.randrange(t)
            truth = ((e + s) % r) & 1
            ans = truth if rng.random() < 0.5 + eps else 1 - truth
            votes += ans ^ (s & 1)
        b = 1 if 2 * votes > m else 0
        bits.append(b)
        e = (inv2 * (e - b)) % r
    return sum(b << i for i, b in enumerate(bits)), e

def recover_curve(Q, P, p, r, L, m, eps, n, rng, t):
    # same reduction on points: Q_{i+1} = [(r+1)/2] (Q_i - b_i P); the oracle is told the true exponent of Q_i
    e = n; Qi = Q; bits = []; inv2 = (r + 1) // 2
    for i in range(L):
        votes = 0
        for _ in range(m):
            s = rng.randrange(t)
            truth = ((e + s) % r) & 1
            ans = truth if rng.random() < 0.5 + eps else 1 - truth
            votes += ans ^ (s & 1)
        b = 1 if 2 * votes > m else 0
        bits.append(b)
        if b: Qi = add(Qi, (P[0], (-P[1]) % p), p)
        Qi = mul(inv2, Qi, p)
        e = (inv2 * (e - b)) % r
    assert Qi == mul(e, P, p)
    return sum(b << i for i, b in enumerate(bits))

def wilson(k, n, z=1.96):
    ph = k / n; d = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / d
    h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
    return round(c - h, 3), round(c + h, 3)

rng = random.Random(904)
sizes = [20, 26, 32]; epss = [0.4, 0.2, 0.1, 0.05]
cells = []; verified = 0; failed_verify = 0; curve_checks = 0; mismatch = 0
for bits in sizes:
    p, b, r, P = make_curve(bits, rng)
    L = r.bit_length(); t = 64
    for eps in epss:
        m = m_for(eps, L, 0.95)
        m90 = m_for(eps, L, 0.90); m99 = m_for(eps, L, 0.99)
        R = 100 if eps >= 0.2 else 60
        ok = 0
        for k in range(R):
            n = rng.randrange(1, r); Q = mul(n, P, p)
            if k < 3:
                nh = recover_curve(Q, P, p, r, L, m, eps, n, rng, t); curve_checks += 1
            else:
                nh, _ = recover_exponent(n, r, L, m, eps, rng, t)
            good = (mul(nh, P, p) == Q)   # every recovered n is verified by [n]P == Q
            if good != (nh % r == n): mismatch += 1
            if good: verified += 1
            else: failed_verify += 1
            ok += good
        lo, hi = wilson(ok, R)
        cells.append({"bits": bits, "r": r, "L": L, "eps": eps, "m": m, "queries_per_recovery": L * m,
                      "queries_range_0.90_0.99": [L * m90, L * m99], "exact_success": round(exact_success(m, eps, L), 4),
                      "measured_success": ok / R, "wilson95": [lo, hi], "recoveries": R,
                      "ratio_to_lnL_over_eps2": round(m / (math.log(L) / eps ** 2), 3),
                      "chernoff_m": math.ceil(math.log(20 * L) / (2 * eps ** 2))})
        assert time.time() - T0 < 110

consistent = all(c["wilson95"][0] <= c["exact_success"] <= c["wilson95"][1] for c in cells)
res = {"ok": mismatch == 0 and verified > 0 and consistent, "recoveries_verified_correct": verified, "recoveries_failed_detected": failed_verify, "verify_mismatches": mismatch,
       "curve_level_recoveries": curve_checks, "cells": cells, "measured_matches_exact_in_wilson": consistent,
       "seconds": round(time.time() - T0, 1)}
print(json.dumps(res))
print("ECDLP_RESULT_JSON: " + json.dumps({"ok": res["ok"]}))

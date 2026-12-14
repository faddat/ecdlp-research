import random, math, json, sys, time
CURVES = {20: (1048549, 1050523), 24: (16776379, 16768657)}
O = None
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
def is_prime(n):
    return n > 1 and all(n % q for q in range(2, int(n ** .5) + 1))
def sqrt_mod(a, p):
    # Tonelli-Shanks (setup only)
    a %= p
    if a == 0: return 0
    if pow(a, (p - 1) // 2, p) != 1: return None
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt * tt % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r
def find_curve(p, n, rng):
    # y^2 = x^3 + b with a point of order exactly n (n prime)
    for b in range(1, 10000):
        for _ in range(3):
            x = rng.randrange(p)
            y = sqrt_mod(x ** 3 + b, p)
            if y is None: continue
            G = (x, y)
            if mul(n, G, p) is None and G is not None:
                return b, G
    raise RuntimeError("no curve")
def dp_rho(p, n, P, Q, theta, rng, cap_factor=6):
    mask = (1 << theta) - 1
    # fixed 3-partition walk on x mod 3: R -> R+P, R+Q, 2R, tracked as (a,b)
    table = {}
    total = 0
    waste = 0
    abandoned = 0
    while True:
        a = rng.randrange(n); b = rng.randrange(n)
        R = add(mul(a, P, p), mul(b, Q, p), p)
        steps = 0
        cap = cap_factor << theta
        while R is not None and steps < cap:
            if (R[0] & mask) == 0:
                break
            s = R[0] % 3
            if s == 0: R = add(R, P, p); a = (a + 1) % n
            elif s == 1: R = add(R, Q, p); b = (b + 1) % n
            else: R = add(R, R, p); a = a * 2 % n; b = b * 2 % n
            steps += 1
        total += steps
        if R is None or steps >= cap:
            waste += steps; abandoned += 1
            continue
        key = R
        if key in table:
            a2, b2 = table[key]
            if (b - b2) % n != 0:
                k = (a2 - a) * pow(b - b2, -1, n) % n
                return k, total, waste, abandoned
        else:
            table[key] = (a, b)
def main():
    t0 = time.time()
    rng = random.Random(20260101)
    cells = {}
    allok = True
    for bits, thetas in ((20, (8, 10, 12)), (24, (10, 12, 14))):
        p, n = CURVES[bits]
        assert is_prime(p) and is_prime(n)
        b, P = find_curve(p, n, rng)
        for theta in thetas:
            tot, ok, wastes, abns = [], True, [], []
            for _ in range(8):
                k0 = rng.randrange(1, n)
                Q = mul(k0, P, p)
                k, steps, w, ab = dp_rho(p, n, P, Q, theta, rng)
                wastes.append(w); abns.append(ab)
                ok = ok and mul(k, P, p) == Q
                tot.append(steps)
            allok = allok and ok
            m = sum(tot) / len(tot)
            cells[f"{bits}bit_theta{theta}"] = {"b": b, "mean_steps": round(m), "ratio": round(m / math.sqrt(n), 3), "waste_frac": round(sum(wastes) / max(1, sum(tot)), 3), "abandoned_walks": sum(abns), "min": min(tot), "max": max(tot), "verified": ok}
    out = {"ok": allok, "cells_count": len(cells), "cells": cells, "pred": round(math.sqrt(math.pi / 2), 4), "seconds": round(time.time() - t0, 1)}
    print(json.dumps(out))
main()

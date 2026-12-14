# Short GLV-coordinate secrets n = a + b*lambda (0 <= a,b < B) on j=0 curves: 2D BSGS and 2D tame/wild kangaroo.
import random, json, math, time
from math import isqrt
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

OPS = [0]
def add(P, Q, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
    else:
        l = (y2 - y1) * pow(x2 - x1, -1, p) % p
    OPS[0] += 1
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)

def neg(P, p): return None if P is None else (P[0], (-P[1]) % p)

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
                if mul(r, P, p) is None:
                    beta = next(pow(g, (p - 1) // 3, p) for g in range(2, p) if pow(g, (p - 1) // 3, p) != 1)
                    phi = (beta * P[0] % p, P[1])
                    for lam in [l for l in range(2, 1)] or []: pass
                    g = 2
                    while True:
                        z = pow(g, (r - 1) // 3, r)
                        if z != 1: break
                        g += 1
                    for lam in (z, z * z % r):
                        if mul(lam, P, p) == phi: return p, b, r, P, lam
                    # fall through: other cube root of unity in F_p
                    phi2 = (beta * phi[0] % p, P[1])
                    for lam in (z, z * z % r):
                        if mul(lam, P, p) == phi2: return p, b, r, P, lam

def bsgs2d(P, Pl, Q, B, p, r):
    OPS[0] = 0
    table = {}; R = None
    for a in range(B):
        table.setdefault(R, a); R = add(R, P, p)
    R = Q
    for b in range(B):
        if R in table:
            return (table[R] + b * LAM[0]) % r, OPS[0]
        R = add(R, neg(Pl, p), p)
    return None, OPS[0]

def kangaroo2d(P, Pl, Q, B, p, r, rng, nsteps=32, wdiv=8, dpdiv=8, ntrail=16, cap_mult=60):
    # Gaudry-Schost style: tame trails start at known (x,y) uniform in [0,2B)^2, wild trails at Q + (x,y)
    # with (x,y) uniform in [0,B)^2; every step adds a table step (da,db) with da,db in [-w,w].
    OPS[0] = 0
    w = max(2, B // wdiv)
    steps = []
    for _ in range(nsteps):
        da, db = rng.randint(-w, w), rng.randint(-w, w)
        steps.append((da, db, add(mul(da % r, P, p), mul(db % r, Pl, p), p)))
    SETUP[0] = OPS[0]                              # table construction is counted in the total
    dpmask = max(1, B // dpdiv)                   # P(distinguished) = 1/dpmask ~ trail length
    seen = {}
    budget = cap_mult * B + 1000
    trails = []
    def new_trail(kind):
        if kind == 0: x, y = rng.randrange(2 * B), rng.randrange(2 * B); pt = add(mul(x, P, p), mul(y, Pl, p), p)
        else: x, y = rng.randrange(B), rng.randrange(B); pt = add(Q, add(mul(x, P, p), mul(y, Pl, p), p), p)
        return [kind, x, y, pt, 0]
    for i in range(ntrail): trails.append(new_trail(i % 2))
    while OPS[0] < budget:
        for i, t in enumerate(trails):
            kind, x, y, pt, ln = t
            if pt is None: trails[i] = new_trail(kind); continue
            da, db, S = steps[(pt[0] * 7 + pt[1]) % nsteps]
            pt = add(pt, S, p); x += da; y += db; ln += 1
            t[1], t[2], t[3], t[4] = x, y, pt, ln
            if pt is not None and pt[0] % dpmask == 0:
                key = pt
                if key in seen:
                    k2, x2, y2 = seen[key]
                    if k2 != kind:
                        tx, ty, wx, wy = (x, y, x2, y2) if kind == 0 else (x2, y2, x, y)
                        n = ((tx - wx) + (ty - wy) * LAM[0]) % r
                        return n, OPS[0]
                else:
                    seen[key] = (kind, x, y)
                trails[i] = new_trail(kind)
            elif ln > 20 * dpmask:
                trails[i] = new_trail(kind)
    return None, OPS[0]

LAM = [0]
SETUP = [0]
def boot(vals, rng, R=1000):
    vals = sorted(vals); n = len(vals)
    means = []
    for _ in range(R):
        means.append(sum(vals[rng.randrange(n)] for _ in range(n)) / n)
    means.sort()
    return round(means[int(0.025 * R)], 3), round(means[int(0.975 * R)], 3)

def run(sizes=(24, 32), Bs=(256, 1024, 4096), solves=50, seed=906, **kw):
    kw.setdefault('wdiv', 16); kw.setdefault('dpdiv', 16)
    rng = random.Random(seed)
    cells = []; bad = 0; total = 0
    for bits in sizes:
        p, b, r, P, lam = make_curve(bits, rng)
        LAM[0] = lam
        Pl = mul(lam, P, p)
        for B in Bs:
            ob, ok_ = [], []; fb = fk = 0
            for _ in range(solves):
                a, bb = rng.randrange(B), rng.randrange(B)
                n = (a + bb * lam) % r
                Q = mul(n, P, p)
                nh, o = bsgs2d(P, Pl, Q, B, p, r); total += 1
                if nh is not None and mul(nh, P, p) == Q: ob.append(o / B)
                else: fb += 1
                nh, o = kangaroo2d(P, Pl, Q, B, p, r, rng, **kw); total += 1
                if nh is not None and mul(nh, P, p) == Q: ok_.append(o / B)
                else: fk += 1
            cells.append({"bits": bits, "r": r, "B": B, "bsgs_ops_over_B": round(sum(ob) / max(1, len(ob)), 3),
                          "bsgs_ci": boot(ob, rng) if ob else None, "bsgs_fail": fb,
                          "kang_ops_over_B": round(sum(ok_) / max(1, len(ok_)), 3),
                          "kang_ci": boot(ok_, rng) if ok_ else None, "kang_fail": fk, "kang_setup_ops_over_B": round(SETUP[0] / B, 3),
                          "rho_class_sqrt_r_over_6": round(math.sqrt(math.pi * r / 2 / 6) / B, 3),
                          "solves": solves})
    return cells, total

if __name__ == "__main__":
    cells, total = run(solves=50)
    ok = all(c["solves"] - c["bsgs_fail"] >= 50 and c["solves"] - c["kang_fail"] >= 50 for c in cells)
    assert time.process_time() < 100
    print(json.dumps({"ok": ok, "solves_attempted": total, "cells": cells, "seconds": round(time.time() - T0, 1)}))
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": ok}))

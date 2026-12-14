"""T-0845: design-independent test of the preprocessing-advice tradeoff S*T^2 ~ r.
Table: S DP-chain endpoints (x,y)->log. Online: r-adding walk from Q+[c]P to the first DP.
One walk gives success for every budget B (success(B) iff first DP within B steps and in table),
so the T-sweep is nested (right-censored survival data); CIs use bootstrap over walks."""
import random, math, json, sys, time
GRID = (0.5, 0.7071, 1.0, 1.4142, 2.0)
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
def isp(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
def sqrtmod(a, p):
    a %= p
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
def make_curve(bits, rng):
    # j=0 curve y^2=x^3+b, p = 1 mod 3, prime order r via the six traces from 4p = u^2 + 3 v^2
    while True:
        p = rng.randrange(1 << (bits - 1), 1 << bits) | 1
        if p % 3 != 1 or not isp(p): continue
        v = 0; found = None
        while 3 * v * v <= 4 * p:
            u2 = 4 * p - 3 * v * v
            u = math.isqrt(u2)
            if u * u == u2: found = (u, v); break
            v += 1
        if not found: continue
        u, v = found
        traces = set()
        for su in (1, -1):
            for sv in (1, -1):
                t2 = su * u + 3 * sv * v
                if t2 % 2 == 0: traces.add(t2 // 2)
            if (su * u) % 1 == 0: traces.add(su * u)
        cands = [p + 1 - t for t in traces if isp(p + 1 - t) and (p + 1 - t) > p // 2]
        for n in cands:
            for b in range(1, 50):
                x = rng.randrange(p)
                y = sqrtmod(x ** 3 + b, p)
                if y is None: continue
                if mul(n, (x, y), p) is None:
                    return p, b, n, (x, y)
def setup_walk(p, n, P, rng):
    s = [rng.randrange(1, n // 3) for _ in range(32)]
    jumps = [mul(si, P, p) for si in s]
    return s, jumps
def walk(R, c, s, jumps, p, n, mask, cap):
    steps = 0
    while steps < cap:
        x = R[0]
        if (x & mask) == 0 and steps > 0:
            return R, c, steps
        j = x & 31 if mask < 31 else (x >> 5) & 31
        R = add(R, jumps[j], p); c = (c + s[j]) % n
        steps += 1
        if R is None: return None, c, steps
    return None, c, steps
def online(R, c, s, jumps, p, n, mask, table, Bmax, P, Q):
    """Walk up to Bmax steps from R = Q + [c]P; at every DP look up the table.
    Return the step of the first table hit whose recovered k verifies [k]P == Q, else None."""
    steps = 0
    while steps < Bmax:
        x = R[0]
        if steps > 0 and (x & mask) == 0 and R in table:
            k = (table[R] - c) % n
            if mul(k, P, p) == Q:
                return steps
        j = x & 31 if mask < 31 else (x >> 5) & 31
        R = add(R, jumps[j], p); c = (c + s[j]) % n
        steps += 1
        if R is None: return None
    return None
def run_cell(bits, S, curve, seed, trials, theta=None):
    p, b, n, P = curve
    rng = random.Random(seed)
    s, jumps = setup_walk(p, n, P, rng)
    L = math.sqrt(n / S)
    if theta is None: theta = max(2, round(math.log2(L)))
    mask = (1 << theta) - 1
    table = {}
    ops = 0
    for _ in range(S):
        a = rng.randrange(n)
        R, c, st = walk(mul(a, P, p), a, s, jumps, p, n, mask, 20 << theta)
        ops += st
        if R is not None: table[R] = c
    data = []
    Bmax = int(2.0 * L) + 1
    for _ in range(trials):
        k0 = rng.randrange(1, n); Q = mul(k0, P, p)
        o = rng.randrange(n); R0 = add(Q, mul(o, P, p), p)
        st = online(R0, o, s, jumps, p, n, mask, table, Bmax, P, Q)
        data.append((st if st is not None else 10 ** 9, st is not None))
    return {"bits": bits, "r": n, "S": S, "theta": theta, "L_pred": round(L, 1), "table_size": len(table), "build_ops": ops, "walks": data}
def fit_c(walks, S, r, grid_steps):
    # MLE of c in P(B) = 1 - exp(-c S B^2 / r) on pooled (walk,B) indicator data (grid_steps = list of B)
    def nll(c):
        tot = 0.0
        for B in grid_steps:
            q = 1 - math.exp(-c * S * B * B / r)
            q = min(max(q, 1e-12), 1 - 1e-12)
            for st, hit in walks:
                succ = hit and st <= B
                tot -= math.log(q) if succ else math.log(1 - q)
        return tot
    lo, hi = 1e-3, 50.0
    for _ in range(60):
        m1 = lo + (hi - lo) / 3; m2 = hi - (hi - lo) / 3
        if nll(m1) < nll(m2): hi = m2
        else: lo = m1
    return (lo + hi) / 2
def main(small=False, fixed=False):
    t0 = time.time()
    sizes = (22, 24, 26) if small else (24, 28, 32, 36)
    trials = 60 if small else 400
    exps = (0.25, 1 / 3, 0.4) if small else (0.25, 0.3, 1 / 3, 0.4, 0.45)
    cells = []
    for bits in sizes:
        crng = random.Random(1000 + bits)
        curve = make_curve(bits, crng)
        p, b, n, P = curve
        theta_fixed = max(2, round(math.log2(math.sqrt(n / max(8, round(n ** (1 / 3)))))))
        for e in exps:
            S = max(8, round(n ** e))
            cell = run_cell(bits, S, curve, 5000 + bits * 100 + int(e * 100), trials, theta=(theta_fixed if fixed else None))
            cells.append(cell)
    return cells, time.time() - t0
if __name__ == "__main__":
    fixed = "--fixed" in sys.argv
    cells, sec = main(small=("--small" in sys.argv), fixed=fixed)
    for cl in cells:
        cl["walks"] = [(-1 if not h else s) for s, h in cl["walks"]]
    json.dump(cells, open("cells_fixed.json" if fixed else "cells_adaptive.json", "w"), separators=(",", ":"))
    print(json.dumps({"ok": True, "cells": len(cells), "seconds": round(sec, 1), "fixed_theta": fixed}))

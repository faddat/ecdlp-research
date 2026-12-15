#!/usr/bin/env python3
# Verifier for T-0979. Pure Python, stdlib only. Reads curves.json + results.z64 next to this file.
import base64, json, math, os, random, sys, time, zlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import analyze
t0 = time.time()
def isp(n):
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
def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0]:
        if (P[1] + Q[1]) % p == 0: return None
        l = (3 * P[0] * P[0] + a) * pow(2 * P[1], -1, p) % p
    else: l = (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
    x = (l * l - P[0] - Q[0]) % p; return (x, (l * (P[0] - x) - P[1]) % p)
def mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = add(R, P, a, p)
        P = add(P, P, a, p); k >>= 1
    return R
curves = json.load(open(os.path.join(HERE, "curves.json")))
for c in curves:
    p, a, b, r, P = c['p'], c['a'], c['b'], c['r'], tuple(c['P'])
    assert 32 <= c['bits'] <= 44 and p.bit_length() == c['bits'] and isp(p) and isp(r)
    assert a % p != 0 and b % p != 0                      # j != 0, 1728
    assert (4 * a ** 3 + 27 * b * b) % p != 0
    assert (P[1] ** 2 - P[0] ** 3 - a * P[0] - b) % p == 0
    assert mul(r, P, a, p) is None and abs(r - p - 1) <= 2 * math.isqrt(p) + 2   # prime order r, Hasse
print("curves certified:", len(curves), "%.1fs" % (time.time() - t0))
data = json.loads(zlib.decompress(base64.b64decode(open(os.path.join(HERE, "results.z64"), "rb").read())))
rows = data["rows"]
# every row: found n equals stored target when status 1; spot-check [n]P == Q on a deterministic sample
bad = 0
for rw in rows:
    if rw[12] == 1: bad += (rw[4] != rw[5])
assert bad == 0
rng = random.Random(5); sample = rng.sample([r for r in rows if r[12] == 1], 300)
for rw in sample:
    c = curves[rw[0]]; P = tuple(c['P']); Q = mul(rw[4], P, c['a'], c['p']); assert mul(rw[5], P, c['a'], c['p']) == Q
print("rows", len(rows), "ok", sum(r[12] == 1 for r in rows), "sample [n]P==Q checked 300  %.1fs" % (time.time() - t0))
# cell counts
cs = analyze.cells(rows, curves)
assert len(curves) >= 3 and all(len(v) >= 40 for v in cs.values())
for ci in range(len(curves)):
    assert len({k[1] for k in cs if k[0] == ci}) == 5 and all(len({k[2] for k in cs if k[0] == ci and k[1] == m}) >= 3 for m in analyze.M_LIST)
print('cells', len(cs))
# recompute statistics (point estimates exact, bootstrap with 150 reps as a sanity interval)
st = json.load(open(os.path.join(HERE, "analysis.json"))) if os.path.exists(os.path.join(HERE, "analysis.json")) else None
c1, c2 = analyze.fit(rows, curves); ci = analyze.boot(rows, curves, 150)
print("c1=%.4f c2=%.4f  boot150 c1 %s c2 %s" % (c1, c2, ci[0], ci[1]))
if st:
    assert abs(st['c1'] - c1) < 1e-9 and abs(st['c2'] - c2) < 1e-9
    assert st['ci_c1'][0] - 0.1 < ci[0][0] and ci[0][1] < st['ci_c1'][1] + 0.1
    tab = analyze.table(rows, curves)
    assert all(abs(x['W'] - y['W']) < 1e-9 for x, y in zip(tab, st['table']) if x['ok'])
print("statistics recomputed %.1fs" % (time.time() - t0))
# independent re-solve on a fresh small random curve: m=4 lockstep walkers, shared DP store, pure Python
def tiny():
    rg = random.Random(99)
    while True:
        p = rg.randrange(1 << 13, 1 << 14) | 1
        if not isp(p): continue
        a, b = rg.randrange(1, p), rg.randrange(1, p)
        if (4 * a ** 3 + 27 * b * b) % p == 0: continue
        sq = {y * y % p: y for y in range(p)}
        pts = [(x, sq[f]) for x in range(p) for f in [(x ** 3 + a * x + b) % p] if f in sq]
        N = 1 + 2 * len([1 for x in range(p) if ((x ** 3 + a * x + b) % p) in sq and sq[(x ** 3 + a * x + b) % p] != 0]) + len([1 for x in range(p) if (x ** 3 + a * x + b) % p == 0])
        if isp(N) and N > 1000:
            return p, a, b, N, pts[3]
p, a, b, N, P = tiny(); assert mul(N, P, a, p) is None
rg = random.Random(1); solved = 0
for trial in range(3):
    n = rg.randrange(1, N); Q = mul(n, P, a, p); J = []
    for _ in range(16):
        u, v = rg.randrange(N), rg.randrange(N); J.append((u, v, add(mul(u, P, a, p), mul(v, Q, a, p), a, p)))
    m, dens = 4, 16 / math.sqrt(N); store = {}; found = None
    def new():
        u, v = rg.randrange(N), rg.randrange(N); return [add(mul(u, P, a, p), mul(v, Q, a, p), a, p), u, v]
    W = [new() for _ in range(m)]; steps = 0
    while found is None and steps < 200 * math.isqrt(N) * m:
        for w in W:
            if w[0] is None: w[:] = new(); continue
            j = J[w[0][0] % 16]; w[0] = add(w[0], j[2], a, p); w[1] = (w[1] + j[0]) % N; w[2] = (w[2] + j[1]) % N; steps += 1
            if w[0] is not None and (w[0][0] * 2654435761 % (1 << 32)) < dens * (1 << 32):
                e = store.get(w[0][0])
                if e and (e[1] - w[2]) % N:
                    cand = (w[1] - e[0]) * pow((e[1] - w[2]) % N, -1, N) % N
                    if mul(cand, P, a, p) == Q: found = cand; break
                else: store[w[0][0]] = (w[1], w[2])
                w[:] = new()
    assert found == n; solved += 1
print("independent re-solve: %d/3 instances on a %d-bit curve, %.1fs" % (solved, p.bit_length(), time.time() - t0))
assert time.time() - t0 < 60
print("VERIFY OK")

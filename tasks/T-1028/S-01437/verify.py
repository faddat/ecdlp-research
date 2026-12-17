"""T-1028 verifier (pure Python stdlib, well under 60 s / 512 MB).
Re-certifies the four curves and the relation 2^k = t+c-1 (mod r); recomputes the LLL bases and box radii; checks Babai
decompositions of random scalars lie in the box; re-verifies all 510 stored solves ([rec]P == Q, rec = sum a_i g_i,
|a_i| <= R_i); runs fresh solves; recomputes the summary statistics."""
import os, sys, json, math, random, time
here = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else os.getcwd()
sys.path.insert(0, here); os.chdir(here)
from multilist import *
import analyze
t0 = time.time()
cs = json.load(open('curves_src.json')); res = json.load(open('results.json'))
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
bases = {}
for ci, c in enumerate(cs):
    p, r, P, b, k, cc, lam, beta = c['p'], c['r'], tuple(c['P']), c['b'], c['bits'], c['c'], c['lam'], c['beta']
    assert p == 2 ** k - cc and isp(p) and isp(r) and p % 3 == 1 and abs(p + 1 - r) <= 2 * math.isqrt(p) + 1
    assert (P[1] ** 2 - P[0] ** 3 - b) % p == 0 and ec_mul(r, P, p) is None
    assert (lam * lam + lam + 1) % r == 0 and pow(beta, 3, p) == 1 and ec_mul(lam, P, p) == (beta * P[0] % p, P[1])
    t = p + 1 - r
    assert pow(2, k, r) == (t + cc - 1) % r
    rng = random.Random(77 + ci)
    for d in (2, 3, 4):
        g = generators(c, d); B = lll(relation_lattice(g, r)); R = box_radii(B)
        assert all(sum(x * y for x, y in zip(row, g)) % r == 0 for row in B)
        det = abs(round(__import__('fractions').Fraction(0) + 0)) if False else None
        bases[(ci, d)] = (g, B, R)
        for _ in range(150):
            n = rng.randrange(r); a = babai_decomp(B, n, g, r)
            assert all(abs(ai) <= Ri for ai, Ri in zip(a, R)), (k, d, a, R)
# stored solves
SCH = {'d2_bsgs': (2, [1], [0]), 'd3_store1': (3, [0, 1], [2]), 'd3_store2': (3, [0], [1, 2]), 'd4_2p2': (4, [0, 1], [2, 3])}
for o in res:
    c = cs[o['ci']]; r, p, P = c['r'], c['p'], tuple(c['P'])
    d = SCH[o['sched']][0]; g, B, R = bases[(o['ci'], d)]
    assert o['R'] == R and o['ok'] and o['rec'] == o['n']
    Q = ec_mul(o['n'], P, p); assert Q[0] == o['Qx']
    assert sum(ai * gi for ai, gi in zip(o['a'], g)) % r == o['n'] and all(abs(ai) <= Ri for ai, Ri in zip(o['a'], R))
    assert ec_mul(o['rec'], P, p) == Q
# fresh solves
fresh = 0
for ci, bits in ((0, 24), (1, 28)):
    c = cs[ci]; p, r, P = c['p'], c['r'], tuple(c['P'])
    for name, (d, L, Rg) in SCH.items():
        if name == 'd3_store2' and bits == 28: continue
        for i in range(2 if bits == 24 else 1):
            g, B, R = bases[(ci, d)]; rng = random.Random(555 + 31 * ci + i + d)
            n = rng.randrange(1, r); Q = ec_mul(n, P, p); ctr = Ctr()
            nrec, a = mitm_solve(c, Q, (L, Rg), g, R, ctr)
            assert nrec == n and ec_mul(nrec, P, p) == Q; fresh += 1
out, slopes = analyze.summarize(res)
ref = json.load(open('summary.json'))
for k, v in out.items():
    assert abs(v['mean_ops'] - ref['cells'][k]['mean_ops']) < 1e-6 and v['verified'] == v['n']
for k, v in slopes.items(): assert abs(v['slope'] - ref['slopes'][k]['slope']) < 1e-9
print(json.dumps({"ok": True, "curves": len(cs), "stored_solves_verified": len(res), "fresh_solves_verified": fresh, "bases": len(bases),
                  "d4_ops_over_sqrt_r": {k: round(v['ops_over_sqrt_r'], 2) for k, v in out.items() if k.startswith('d4')}, "seconds": round(time.time() - t0, 1)}))
assert time.time() - t0 < 60

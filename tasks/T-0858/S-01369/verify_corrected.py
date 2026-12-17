#!/usr/bin/env python3
"""Verifier for the corrected T-0858 package.

It independently checks:
  * the original 24-40 bit S-01294 records (s01294/data.json, s01294/results.b64), and
  * the new fresh 20-bit pure-Python extension (20bit_results.b64).
All arithmetic below is reviewer/author code written from scratch; it does not import
the simulator or the earlier verifier.
"""
import base64, json, math, statistics, sys, zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MASK64 = (1 << 64) - 1

def is_prime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, t = n - 1, 0
    while d % 2 == 0: d //= 2; t += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if a == 0: continue
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(t - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def add(p, a, P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def mul(p, a, k, P):
    R = None
    while k:
        if k & 1: R = add(p, a, R, P)
        P = add(p, a, P, P)
        k >>= 1
    return R

def check_curve(c, wanted_bits):
    p, a, b, N, P = c['p'], c['a'], c['b'], c['N'], tuple(c['P'])
    assert p.bit_length() == wanted_bits and c['bits'] == wanted_bits
    assert is_prime(p) and is_prime(N) and N != p
    assert (4 * a * a * a + 27 * b * b) % p != 0
    assert (P[1] * P[1] - P[0] ** 3 - a * P[0] - b) % p == 0
    assert mul(p, a, N, P) is None
    assert abs(N - (p + 1)) <= 2 * math.isqrt(p)
    # N prime, ord(P)=N and Hasse's interval force #E(F_p)=N.

def splitmix(x):
    x = (x + 0x9E3779B97F4A7C15) & MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK64
    return (x ^ (x >> 31)) & MASK64

def alpha(s):
    return math.sqrt(s / (s - 1.0) * (1.0 + 1.0 / s ** 2 + 3.5 / s ** 3))

def model_median(s, T, d, N):
    theta = 2.0 ** -d
    a = alpha(s)
    beta = T / (theta * math.sqrt(N))
    def lam(c):
        x = c / beta
        if x < 1e-4:
            num = beta * beta * (x ** 3 / 6 - x ** 4 / 24 + x ** 5 / 120)
        else:
            num = 0.5 * c * c - beta * c + beta * beta * (1 - math.exp(-x))
        return max(num, 0.0) / (a * a)
    lo, hi = 0.0, 1.0
    while lam(hi) < math.log(2): hi *= 2
    for _ in range(100):
        mid = (lo + hi) / 2
        if lam(mid) < math.log(2): lo = mid
        else: hi = mid
    return (1 + theta) * (lo + hi) / 2, beta

def summarize(values, n):
    v = sorted(values)
    med = statistics.median(v)
    lo = v[max(0, math.floor(.5 * n - .98 * math.sqrt(n)))]
    hi = v[min(n - 1, math.ceil(.5 * n + .98 * math.sqrt(n)) - 1)]
    return med, lo, hi

# ---------- original 24-40-bit records ----------
od = json.loads((ROOT / 's01294/data.json').read_text())
old = zlib.decompress(base64.b64decode((ROOT / 's01294/results.b64').read_text()))
NS = od['solves']; curves = od['curves']; cfgs = od['cfgs']
old_cells = []
for ci, c in enumerate(curves):
    check_curve(c, c['bits'])
    for gi, g in enumerate(cfgs):
        if g['bits'] == c['bits']:
            for mode in (0, 1): old_cells.append((ci, gi, mode))
assert len(old_cells) == 80 and len(old) == 9 * NS * len(old_cells)
old_rows = []; old_bad = old_uns = 0
for cell, (ci, gi, mode) in enumerate(old_cells):
    c, g = curves[ci], cfgs[gi]; N = c['N']; vals = []
    for i in range(NS):
        o = 9 * (cell * NS + i)
        ops = int.from_bytes(old[o:o + 4], 'little')
        delta = int.from_bytes(old[o + 4:o + 9], 'little')
        if delta == (1 << 40) - 1:
            old_uns += 1; vals.append(ops / math.sqrt(N)); continue
        ntrue = 1 + splitmix(splitmix(od['seed'] ^ 0xABCDEF ^ (cell << 24) ^ i)) % (N - 1)
        nrec = ntrue ^ delta
        P = tuple(c['P']); Q = mul(c['p'], c['a'], ntrue, P)
        if not (0 <= nrec < N) or mul(c['p'], c['a'], nrec, P) != Q:
            old_bad += 1
        vals.append(ops / math.sqrt(N))
    med, lo, hi = summarize(vals, NS)
    pred, beta = model_median(g['s'], g['T'], g['d'], N)
    th = 2.0 ** -g['d']
    b2 = (1 + th) * (1.1774 * alpha(g['s']) + beta)
    old_rows.append(dict(dataset='24-40(S-01294)', cell=cell, bits=c['bits'], curve=ci, s=g['s'],
                         T=g['T'], d=g['d'], mode=mode, beta=beta, med=med, m0=pred,
                         b1=1.4, b2=b2, ci_lo=lo, ci_hi=hi, cover=(lo <= pred <= hi)))

# ---------- new fresh 20-bit records ----------
nd = json.loads(zlib.decompress(base64.b64decode((ROOT / '20bit_results.b64').read_text())))
assert nd['bit_length'] == 20 and nd['solves_per_cell'] == 300
assert len(nd['curves']) == 2 and len(nd['cells']) == 16
for c in nd['curves']: check_curve(c, 20)
new_bad = new_uns = 0; new_rows = []
for cell_obj in nd['cells']:
    c = nd['curves'][cell_obj['curve']]; N = c['N']; vals = []
    assert len(cell_obj['records']) == 300
    for ops, ntrue, nrec, solved in cell_obj['records']:
        if not solved or nrec is None:
            new_uns += 1; vals.append(ops / math.sqrt(N)); continue
        if not (1 <= ntrue < N and 0 <= nrec < N):
            new_bad += 1; continue
        P = tuple(c['P']); Q = mul(c['p'], c['a'], ntrue, P)
        if mul(c['p'], c['a'], nrec, P) != Q: new_bad += 1
        vals.append(ops / math.sqrt(N))
    med, lo, hi = summarize(vals, 300)
    pred, beta = model_median(cell_obj['s'], cell_obj['T'], cell_obj['d'], N)
    th = 2.0 ** -cell_obj['d']
    b2 = (1 + th) * (1.1774 * alpha(cell_obj['s']) + beta)
    new_rows.append(dict(dataset='20(new)', cell=len(new_rows), bits=20, curve=cell_obj['curve'],
                         s=cell_obj['s'], T=cell_obj['T'], d=cell_obj['d'], mode=cell_obj['mode'],
                         beta=beta, med=med, m0=pred, b1=1.4, b2=b2, ci_lo=lo, ci_hi=hi,
                         cover=(lo <= pred <= hi)))

allrows = old_rows + new_rows

def stats(rows):
    es = [(r['m0'] - r['med']) / r['med'] for r in rows]
    return dict(n=len(rows), within15=sum(abs(e) <= .15 for e in es),
                mean_abs_error_pct=100 * sum(abs(e) for e in es) / len(es),
                max_abs_error_pct=100 * max(abs(e) for e in es),
                bias_pct=100 * sum(es) / len(es),
                ci_cover=sum(r['cover'] for r in rows),
                b1_within15=sum(abs((r['b1'] - r['med']) / r['med']) <= .15 for r in rows),
                b2_within15=sum(abs((r['b2'] - r['med']) / r['med']) <= .15 for r in rows))

so, sn, sa = stats(old_rows), stats(new_rows), stats(allrows)
verified_old = 24000 - old_uns - old_bad
verified_new = 4800 - new_uns - new_bad
ok = (old_bad == 0 and old_uns == 0 and new_bad == 0 and new_uns == 0 and
      so['within15'] == 80 and sn['within15'] == 16 and sa['within15'] == 96)
print('old:', json.dumps(so, sort_keys=True))
print('new:', json.dumps(sn, sort_keys=True))
print('all:', json.dumps(sa, sort_keys=True))
# Emit all final fields in a compact JSON object on the final stdout line.
out = dict(ok=ok, verified=verified_old + verified_new, bad=old_bad + new_bad,
           unsolved=old_uns + new_uns, cells_total=96, cells_within15=sa['within15'],
           within15_24_40=so['within15'], within15_20=sn['within15'],
           ci_cover=sa['ci_cover'], max_abs_error_pct=round(sa['max_abs_error_pct'], 6),
           mean_abs_error_pct=round(sa['mean_abs_error_pct'], 6), bias_pct=round(sa['bias_pct'], 6),
           b1_within15=sa['b1_within15'], b2_within15=sa['b2_within15'])
print('ECDLP_RESULT_JSON: ' + json.dumps(out, sort_keys=True))

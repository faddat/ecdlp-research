#!/usr/bin/env python3
"""Stdlib-only verifier for T-1366: Macaulay-row saturation degree of the S_4(x1,x2,x3,x4)=0 factor-base system on j=0 curves,
orbit-closed factor base, full algebra vs G6-quotient (mu_3-invariant sector), and unstructured factor base.
Checks curve certificates, S_4 identities, factor-base/target validity, solution counts by brute force, structural invariants of every
rank table, and exact pure-Python recomputation of rank tables of selected systems."""
import json, os, sys, time, random, math, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s4lib import *
t0 = time.time(); HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, 'data.json'))); ok = True; msgs = []
def fail(m):
    global ok; ok = False; msgs.append(m)
def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def ec_mul(k, P, p):
    R = None
    while k:
        if k & 1: R = ec_add(R, P, p)
        P = ec_add(P, P, p); k >>= 1
    return R
curves = D['curves']; S4 = []
rnd = random.Random(5)
for cv in curves:
    p, b, r, P, om = cv['p'], cv['b'], cv['r'], tuple(cv['P']), cv['omega']
    if not (is_prime(p) and p % 3 == 1 and is_prime(r)): fail('prime')
    if (P[1]*P[1] - P[0]**3 - b) % p: fail('point')
    if ec_mul(r, P, p) is not None or abs(p+1-r) > 2*math.isqrt(p)+1: fail('order')
    if pow(om, 3, p) != 1 or om == 1: fail('omega')
    S = s4_poly(p, b); S4.append(S)
    if max(sum(e) for e in S) != 12 or any(sum(e) % 3 for e in S): fail('S4 degree/weight')
    for _ in range(12):   # S_4 vanishes on genuine relations
        pts = []
        while len(pts) < 3:
            Pt = point_of_x(rnd.randrange(1, p), p, b)
            if Pt and Pt[1]: pts.append(Pt)
        R = ec_add(ec_add(pts[0], pts[1], p), pts[2], p)
        if R is None: continue
        if peval(S, [pts[0][0], pts[1][0], pts[2][0], R[0]], p): fail('S4 not vanishing')
        # and phi-equivariance: S_4(beta x) = S_4(x)
        if peval(S, [pts[0][0]*om % p, pts[1][0]*om % p, pts[2][0]*om % p, R[0]*om % p], p): fail('S4 phi')
def nsol_fast(S, fb, c, om, p):
    # S as polynomial in x4 with coefficients in x1..x3
    byd = {}
    for e, co in S.items(): byd.setdefault(e[3], []).append((e, co))
    pw = {x: [pow(x, k, p) for k in range(5)] for x in fb}
    tg = [c, c*om % p, c*om*om % p]; n = 0
    for a in fb:
        for b2 in fb:
            for c3 in fb:
                A = [sum(co*pw[a][e[0]]*pw[b2][e[1]]*pw[c3][e[2]] for e, co in byd.get(d, [])) % p for d in range(5)]
                for t in tg:
                    v = 0
                    for d in range(4, -1, -1): v = (v*t + A[d]) % p
                    if v == 0: n += 1
    return n
def std_counts(m):
    cnt = {}
    for e in itertools.product(range(m), range(m), range(m), range(3)):
        d = sum(e); cnt[d] = cnt.get(d, 0) + 1
    return cnt
nsol_checked = 0; nsys = 0
for s in D['systems']:
    nsys += 1
    cv = curves[s['ci']]; p, b, om = cv['p'], cv['b'], cv['omega']; m = s['m']; fb = s['fb']; c = s['c']
    if len(set(fb)) != m or len(fb) != m: fail('fb size')
    for x in fb + [c]:
        Pt = point_of_x(x, p, b)
        if x % p == 0 or Pt is None or Pt[1] == 0: fail('invalid x')
    closed = all((x*om % p) in fb for x in fb)
    if closed != (s['variant'] == 'closed'): fail('closure flag')
    # brute-force solution count for a deterministic subset (all m<=9, every other system for m=12)
    if m <= 9 or s['k'] % 2 == 0:
        if nsol_fast(S4[s['ci']], fb, c, om, p) != s['nsol']: fail('nsol %d %d %d' % (s['ci'], m, s['k']))
        nsol_checked += 1
    if s['kind'] == 'null' and s['nsol'] != 0: fail('null with solutions')
    if s['kind'] == 'planted' and s['nsol'] == 0: fail('planted without solutions')
    g = s['groups']; cnt = std_counts(m); dmax = 3*(m-1)+2
    if s['variant'] == 'closed':
        if s['nsol'] % 3: fail('nsol mod 3')
        for w in range(3):
            G = g[str(w)]; rows = G['rows']; rk = G['ranks']
            if G['dim'] != m**3*3//3 or len(rows) != dmax+1: fail('dims')
            exp = [cnt.get(d, 0) if d % 3 == w else 0 for d in range(dmax+1)]
            if rows != exp: fail('row counts')
            if any(rk[i] > rk[i+1] for i in range(len(rk)-1)) or any(rk[i] > sum(rows[:i+1]) for i in range(len(rk))): fail('rank monotone')
            if G['dim'] - rk[-1] != s['nsol']//3: fail('dim-rank != nsol/3')
    else:
        G = g['full']; rows = G['rows']; rk = G['ranks']
        if G['dim'] != m**3*3 or rows != [cnt.get(d, 0) for d in range(dmax+1)]: fail('random dims')
        if G['dim'] - rk[-1] != s['nsol']: fail('random dim-rank')
# exact pure-Python recomputation of rank tables (closed, m=6): first 6 systems spread over curves
reps = 0; repbad = 0
sel = [s for s in D['systems'] if s['variant'] == 'closed' and s['m'] == 6 and s['k'] in (0, 3)][:6]
for s in sel:
    cv = curves[s['ci']]; p = cv['p']
    alg = Alg(p, s['fb'], pow(s['c'], 3, p)); rb = rows_by_degree(alg, S4[s['ci']])
    for w in range(3):
        batches = [[v for mon, v in rb.get(d, []) if weight(mon) == w] for d in range(3*(6-1)+3)]
        if ranks_py(batches, p) != s['groups'][str(w)]['ranks']: repbad += 1
        reps += 1
if repbad: fail('%d rank replays differ' % repbad)
# headline invariants
def sat(r): return next(i for i, x in enumerate(r) if x == r[-1])
summ = {'quot_eq_full_veronese': 0, 'closed': 0, 'quot_sat_is_3m-1': 0}
for s in D['systems']:
    if s['variant'] != 'closed': continue
    m = s['m']; sw = [sat(s['groups'][str(w)]['ranks']) for w in range(3)]
    ver = [(sw[w]-w)//3 for w in range(3)]
    summ['closed'] += 1; summ['quot_eq_full_veronese'] += (ver[0] == max(ver)); summ['quot_sat_is_3m-1'] += (sw[0] == 3*(m-1))
    if s['kind'] == 'null' and sw[0] != 3*(m-1): fail('null sector0 sat')
if summ['quot_eq_full_veronese'] != summ['closed']: fail('quotient Veronese degree below full somewhere')
res = dict(ok=ok, systems=nsys, curves=len(curves), nsol_bruteforce=nsol_checked, rank_replays=reps, replay_mismatch=repbad,
           quot_veronese_equals_full=summ['quot_eq_full_veronese'], closed_systems=summ['closed'], quot_sat_eq_3m_minus_3=summ['quot_sat_is_3m-1'],
           seconds=round(time.time()-t0, 1))
print(json.dumps(res))
if msgs: print(msgs[:6], file=sys.stderr)

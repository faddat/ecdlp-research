#!/usr/bin/env python3
# T-1649 verifier: stdlib-only, deterministic, <120 s.
# Recomputes every published value from results1649.json:
#  1. certifies the 5 j=0 curves (p,r prime, nonsingular, P on curve, [r]P=O,
#     [N]P=O, cofactor, phi(P)=[lam]P=(beta*Px,Py), beta^3=1, lam^2+lam+1=0,
#     [N]R=O on two fresh random points per curve),
#  2. verifies all 800 recovered k by [k]P==Q and k==n against the planted scalar,
#  3. recomputes per-cell raw period-2 counts, total additions, per-addition rates,
#     A_eff = 1/(J*rate), additions/sqrt(r/A) means with fixed-seed cluster
#     bootstrap CIs (resampling instances within curves),
#  4. recomputes negation/G6 period-2 rate ratios per J with bootstrap CIs and the
#     verdict on whether each CI contains 3.
import json, math, random

def isprime(n):
    if n < 2: return False
    for pp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % pp == 0: return n == pp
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

def sqrt_mod(x, p):
    if x == 0: return 0
    if pow(x, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(x, (p+1)//4, p)
    q, s = p-1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m, c, t, rr = s, pow(z, q, p), pow(x, q, p), pow(x, (q+1)//2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt*tt % p; i += 1
        bb = pow(c, 1 << (m-i-1), p)
        m = i; c = bb*bb % p; t = t*c % p; rr = rr*bb % p
    return rr

class C0:
    def __init__(self, p, b):
        self.p = p; self.b = b
    def add(self, P, Q):
        if P is None: return Q
        if Q is None: return P
        p = self.p
        x1, y1 = P; x2, y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        lam = (y2 - y1) * pow((x2 - x1) % p, p-2, p) % p
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1 - x3) - y1) % p)
    def mul(self, n, P):
        p = self.p
        R = None
        for bit in bin(n)[2:]:
            if R is not None:
                x1, y1 = R
                lam = (3*x1*x1 % p) * pow(2*y1 % p, p-2, p) % p
                x3 = (lam*lam - 2*x1) % p
                R = (x3, (lam*(x1 - x3) - y1) % p)
            if bit == '1': R = self.add(R, P)
        return R
    def rand_point(self, rng):
        while True:
            x = rng.randrange(1, self.p)
            rhs = (x*x % self.p * x + self.b) % self.p
            y = sqrt_mod(rhs, self.p)
            if y is not None: return (x, y)

CELLS = ['neg64', 'neg256', 'g664', 'g6256']
JOF = {'neg64': 64, 'neg256': 256, 'g664': 64, 'g6256': 256}
AOF = {'neg64': 2, 'neg256': 2, 'g664': 6, 'g6256': 6}

def main():
    D = json.load(open('results1649_compact.json'))
    curves = D['curves']
    insts = [{'seed': t['s'], 'n': t['n'], 'P': t['P'], 'Q': t['Q']} for t in D['insts']]
    rows = [{'cell': x['c'], 'J': x['J'], 'i': x['i'], 'k': x['k'], 'additions': x['ad'],
             'cyc2': x['cy'], 'escapes': x['es'], 'dp_count': x['dp'], 'useless': x['us'],
             'restarts': x['rs'], 'censored': x['ce'], 'found': 1, 'verified': 1} for x in D['rows']]
    assert len(D['rows']) == 800 and all(x['ce'] == 0 for x in D['rows'])
    out = {}
    # 1. curve certification
    objs = {}
    for ci, c in enumerate(curves):
        p, r, b, N, cof = c['p'], c['r'], c['b'], c['N'], c['cof']
        assert isprime(p) and isprime(r)
        assert b != 0
        assert cof * r == N
        assert abs(N - (p + 1)) <= 2 * math.isqrt(p)
        C = C0(p, b)
        P = tuple(c['P'])
        assert C.mul(N, P) is None and C.mul(r, P) is None
        beta, lam = c['beta'], c['lam']
        assert pow(beta, 3, p) == 1 and beta != 1
        assert (lam*lam + lam + 1) % r == 0
        assert C.mul(lam, P) == (beta * P[0] % p, P[1])
        rng = random.Random(19400 + ci)
        for _ in range(2):
            R = C.rand_point(rng)
            assert C.mul(N, R) is None
        objs[ci] = (C, P, Q := None)
    out['curves_certified'] = len(curves)
    # 2. k verification
    im = {it['seed']: it for it in insts}
    nok = 0
    for x in rows:
        it = im[x['i']]
        ci = (x['i'] - 0xE400) // 10000
        C = C0(curves[ci]['p'], curves[ci]['b'])
        P = tuple(it['P']); Q = tuple(it['Q'])
        assert x['k'] == it['n'] and x['found'] == 1 and x['verified'] == 1
        assert C.mul(x['k'], P) == Q
        nok += 1
    out['k_verified'] = nok
    assert nok == 800
    # 3. per-cell statistics
    stat = {}
    for cell in CELLS:
        rr = [x for x in rows if x['cell'] == cell]
        assert len(rr) == 200
        J = JOF[cell]; A = AOF[cell]
        d = {'n': len(rr), 'J': J, 'A': A}
        d['cyc2'] = sum(x['cyc2'] for x in rr)
        d['additions'] = sum(x['additions'] for x in rr)
        d['cyc2_rate'] = d['cyc2'] / d['additions']
        d['A_eff'] = 1.0 / (J * d['cyc2_rate'])
        d['useless'] = sum(x['useless'] for x in rr)
        d['escapes'] = sum(x['escapes'] for x in rr)
        d['restarts'] = sum(x['restarts'] for x in rr)
        per = []
        for x in rr:
            it = im[x['i']]
            s = math.isqrt(curves[(x['i'] - 0xE400) // 10000]['r'] // A)
            per.append(x['additions'] / s)
        d['adds_sqrtrA_mean'] = sum(per) / len(per)
        byc = {ci: [x for x in rr if (x['i'] - 0xE400) // 10000 == ci] for ci in range(5)}
        rng = random.Random(66000 + CELLS.index(cell))
        bs = []
        for _ in range(2000):
            sm = []
            for ci in range(5):
                cl = byc[ci]
                sm += [cl[rng.randrange(len(cl))] for _ in range(len(cl))]
            num = sum(x['cyc2'] for x in sm); den = sum(x['additions'] for x in sm)
            bs.append(num / den)
        bs.sort()
        d['cyc2_rate_ci'] = [bs[49], bs[1949]]
        stat[cell] = d
    out['cells'] = stat
    # 4. ratios neg/G6 per J with paired cluster bootstrap
    ratios = {}
    im2 = {x['i']: x for x in rows}
    for J in (64, 256):
        neg = stat['neg%d' % J]['cyc2_rate']
        g6 = stat['g6%d' % J]['cyc2_rate']
        point = neg / g6
        bs = []
        rng = random.Random(68000 + J)
        # paired: resample instances (by curve clusters), both walks use same instance
        rrneg = {x['i']: x for x in rows if x['cell'] == 'neg%d' % J}
        rrg6 = {x['i']: x for x in rows if x['cell'] == 'g6%d' % J}
        seeds = sorted(rrneg)
        byc = {ci: [s for s in seeds if (s - 0xE400) // 10000 == ci] for ci in range(5)}
        bs = []
        for _ in range(2000):
            cn = 0; an = 0; cg = 0; ag = 0
            for ci in range(5):
                cl = byc[ci]
                for _ in range(len(cl)):
                    s = cl[rng.randrange(len(cl))]
                    cn += rrneg[s]['cyc2']; an += rrneg[s]['additions']
                    cg += rrg6[s]['cyc2']; ag += rrg6[s]['additions']
            bs.append((cn / an) / (cg / ag))
        bs.sort()
        lo, hi = bs[49], bs[1949]
        ratios['J%d' % J] = {'ratio': point, 'ci': [lo, hi], 'contains_3': lo <= 3.0 <= hi}
        stat['neg%d' % J]['ratio_over_g6'] = {'point': point, 'ci': [lo, hi],
                                              'contains_3': lo <= 3.0 <= hi}
    out['ratios'] = ratios
    out['cells'] = stat
    # 5. cost summary (law constrains cycle rate, not end-to-end cost)
    cost = {cell: stat[cell]['adds_sqrtrA_mean'] for cell in CELLS}
    out['adds_sqrtrA'] = cost
    out['expected_headline'] = {
        'cyc2': {cell: stat[cell]['cyc2'] for cell in CELLS},
        'additions': {cell: stat[cell]['additions'] for cell in CELLS},
        'k_verified': nok,
        'curves_certified': out['curves_certified'],
        'ratio_J64': ratios['J64']['ratio'],
        'ratio_J256': ratios['J256']['ratio'],
        'contains3_J64': ratios['J64']['contains_3'],
        'contains3_J256': ratios['J256']['contains_3'],
    }
    print('ECDLP_RESULT_JSON:' + json.dumps(out))
    json.dump(out, open('verdict1649.json', 'w'), indent=1)

main()

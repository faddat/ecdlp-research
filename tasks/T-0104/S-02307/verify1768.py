#!/usr/bin/env python3
# T-1768 verifier: stdlib-only, deterministic.
# Recomputes from results1768_compact.json:
#  1. curve certification (p,r prime, nonsingular, P on curve, [r]P=O, [N]P=O,
#     cofactor, Hasse, [N]R=O on a fresh random point per curve),
#  2. all 1200 k by [k]P==Q and k==n,
#  3. per-cell raw mean merge-breaking events per trail (with trails = restarts + W),
#     additions per solve and additions/sqrt(r) with fixed-seed cluster bootstrap CIs,
#  4. the two predicted usable fractions per x (1/(1+x) geometric, 1-exp(-1/x)
#     deterministic), base cost calibrated from arm G at x=4, out-of-sample predicted
#     costs for the other five cells, and the verdict on whether the mean alone
#     suffices.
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

CELLS = ['G4', 'D4', 'G8', 'D8', 'G32', 'D32']
XOF = {'G4': 4, 'D4': 4, 'G8': 8, 'D8': 8, 'G32': 32, 'D32': 32}
W = 16

def main():
    D = json.load(open('results1768_compact.json'))
    curves = D['curves']
    insts = [{'seed': t['s'], 'n': t['n'], 'P': t['P'], 'Q': t['Q']} for t in D['insts']]
    rows = [{'cell': x['c'], 'i': x['i'], 'k': x['k'], 'additions': x['ad'],
             'escapes': x['es'], 'useless': x['us'], 'restarts': x['rs'],
             'censored': x['ce']} for x in D['rows']]
    out = {}
    # 1. certification
    for ci, c in enumerate(curves):
        p, r, b, N, cof = c['p'], c['r'], c['b'], c['N'], c['cof']
        assert isprime(p) and isprime(r)
        assert (4*b*0 + 27*b*b) % p != 0  # a=0
        C = C0(p, b)
        P = tuple(c['P'])
        assert C.mul(N, P) is None and C.mul(r, P) is None
        assert cof * r == N
        assert abs(N - (p + 1)) <= 2 * math.isqrt(p)
        rng = random.Random(17700 + ci)
        R = C.rand_point(rng)
        assert C.mul(N, R) is None
    out['curves_certified'] = len(curves)
    # 2. k verification
    im = {it['seed']: it for it in insts}
    objs = {ci: C0(c['p'], c['b']) for ci, c in enumerate(curves)}
    nok = 0
    for x in rows:
        it = im[x['i']]
        ci = (x['i'] - 0xF700) // 10000
        C = objs[ci]
        P = tuple(it['P']); Q = tuple(it['Q'])
        assert x['k'] == it['n']
        assert C.mul(x['k'], P) == Q
        nok += 1
    assert nok == 1200
    out['k_verified'] = nok
    # 3. per-cell statistics
    stat = {}
    for cell in CELLS:
        rr = [x for x in rows if x['cell'] == cell]
        assert len(rr) == 200
        d = {}
        d['events'] = sum(x['escapes'] for x in rr)
        d['trails'] = sum(x['restarts'] for x in rr) + W * len(rr)
        d['events_per_trail'] = d['events'] / d['trails']
        d['additions'] = sum(x['additions'] for x in rr)
        d['events_per_add'] = d['events'] / d['additions']
        per = []
        for x in rr:
            it = im[x['i']]
            s = math.isqrt(curves[(x['i'] - 0xF700) // 10000]['r'])
            per.append(x['additions'] / s)
        d['adds_sqrtr_mean'] = sum(per) / len(per)
        byc = {ci: [x for x in rr if (x['i'] - 0xF700) // 10000 == ci] for ci in range(5)}
        rng = random.Random(77000 + CELLS.index(cell))
        bs = []
        for _ in range(2000):
            sm = []
            for ci in range(5):
                cl = byc[ci]
                sm += [cl[rng.randrange(len(cl))] for _ in range(len(cl))]
            bs.append(sum(x['additions'] for x in sm) / (math.isqrt(sum(math.isqrt(curves[(x['i'] - 0xF700) // 10000]['r']) for x in sm) // len(sm))))
        bs.sort()
        d['adds_sqrtr_ci'] = [bs[49], bs[1949]]
        d['cap_events'] = sum(x['censored'] for x in rr)
        d['useless'] = sum(x['useless'] for x in rr)
        stat[cell] = d
    out['cells'] = stat
    # 4. predictions and verdict
    preds = {}
    base = stat['G4']['adds_sqrtr_mean'] * (1.0 / (1.0 + 4.0))
    out['base_cost_adds_sqrtr'] = base
    for cell in CELLS:
        x = XOF[cell]
        fG = 1.0 / (1.0 + x)
        fD = 1.0 - math.exp(-1.0 / x)
        f = fG if cell.startswith('G') else fD
        preds[cell] = {'x': x, 'f_geom': fG, 'f_det': fD, 'f_used': f,
                       'pred_adds_sqrtr': base / f,
                       'meas_adds_sqrtr': stat[cell]['adds_sqrtr_mean'],
                       'ci': stat[cell]['adds_sqrtr_ci']}
    out['predictions'] = preds
    # verdict quantities
    v = {}
    v['events_per_trail'] = {cell: stat[cell]['events_per_trail'] for cell in CELLS}
    v['events_per_add'] = {cell: stat[cell]['events_per_add'] for cell in CELLS}
    v['ratio_D_over_G_measured'] = {
        'x4': stat['D4']['adds_sqrtr_mean'] / stat['G4']['adds_sqrtr_mean'],
        'x8': stat['D8']['adds_sqrtr_mean'] / stat['G8']['adds_sqrtr_mean'],
        'x32': stat['D32']['adds_sqrtr_mean'] / stat['G32']['adds_sqrtr_mean']}
    v['ratio_D_over_G_predicted'] = {
        'x4': preds['D4']['f_geom'] / preds['D4']['f_det'] if False else preds['G4']['f_used'] / preds['D4']['f_used'],
        'x8': preds['G8']['f_used'] / preds['D8']['f_used'],
        'x32': preds['G32']['f_used'] / preds['D32']['f_used']}
    out['verdict'] = v
    out['expected_headline'] = {
        'k_verified': nok,
        'curves_certified': out['curves_certified'],
        'events_per_trail': {c: round(v['events_per_trail'][c], 4) for c in CELLS},
        'events_per_add': {c: round(v['events_per_add'][c], 6) for c in CELLS},
        'adds_sqrtr_mean': {c: round(stat[c]['adds_sqrtr_mean'], 4) for c in CELLS},
        'cap_events_total': sum(stat[c]['cap_events'] for c in CELLS),
    }
    print('ECDLP_RESULT_JSON:' + json.dumps(out))
    json.dump(out, open('verdict1768.json', 'w'), indent=1)

main()

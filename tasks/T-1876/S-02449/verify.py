#!/usr/bin/env python3
"""T-1876 verifier.

Negation-map distinguished-point walk (A = 2) with one shared table and m independent jump
tables, m in {1, 2, 4, 16}, 16 walkers, J = 256, cycle lags 2 to 4, trail cap 40*2^DB steps
per walker, censor cap 40*sqrt(m)*sqrt(1+x)*sqrt(r) additions fixed before the grid ran.
DB in {7, 9, 11, 14}, so x = 2^DB/(A*J) runs 0.25, 1, 4, 32.  Both escape rules on the
identical instances with identical walker starts: the jump tables are built from a second
random stream that the walker starts do not share, so changing m does not move the starts.

Two merge-loss factors are on the board.  T-1769 priced independent jump tables at sqrt(m).
T-1718 / S-02241 and T-1660 / S-02395 priced an escape that is not a function of the class
at sqrt(1+x), and one that is at nothing.  Both are paid for destroyed trail merges, so
either they are independent and compound,

    M1  cost/sqrt(r) = c*sqrt(m)*sqrt(1+x) + w*2^DB/sqrt(r)     for the random escape
        cost/sqrt(r) = c*sqrt(m)           + w*2^DB/sqrt(r)     for the class-functional one

or they are one mechanism counted twice and the larger of the two binds,

    M2  cost/sqrt(r) = c*max(sqrt(m), sqrt(1+x)) + w*2^DB/sqrt(r)   for the random escape
        cost/sqrt(r) = c*sqrt(m)                 + w*2^DB/sqrt(r)   for the class-functional one

with c = sqrt(pi/4) and w = 16.  The discriminating observable is the paired ratio of the
two escapes at fixed m: M1 keeps it at sqrt(1+x) for every m, M2 drives it to 1 once
sqrt(m) exceeds sqrt(1+x).  Neither model has a parameter fitted here.

Deterministic, standard library only.  The last stdout line repeats a flat headline after
ECDLP_RESULT_JSON:.
"""
import base64, json, math, os, random, sys, zlib

HERE = os.path.dirname(os.path.abspath(__file__))
A = 2
JTAB = 256
WALKERS = 16
CAPM = 40
ESCW = 4
C = math.sqrt(math.pi / (2 * A))
DBS = (7, 9, 11, 14)
MTABS = (1, 2, 4, 16)
SIZES = (40, 44)
EMODES = (2, 1)
NCOL = 49
BOOT = 2000
FIELDS = 'solved k adds dps entries useless escapes capped restarts degen'.split()

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def ec_add(P, Q, p, a):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        l = (3 * x1 * x1 + a) % p * pow(2 * y1 % p, -1, p) % p
    else:
        l = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)

def ec_mul(k, P, p, a):
    R = None; Q = P
    while k:
        if k & 1: R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a); k >>= 1
    return R

def g(row, name):
    return row[9 + FIELDS.index(name)]

def boot_ratio(clusters, seed):
    rng = random.Random(seed)
    n = len(clusters)
    dn = sum(c[1] for c in clusters)
    base = sum(c[0] for c in clusters) / dn if dn else None
    vals = []
    for _ in range(BOOT):
        num = 0.0; den = 0.0
        for _ in range(n):
            c = clusters[rng.randrange(n)]; num += c[0]; den += c[1]
        if den: vals.append(num / den)
    vals.sort()
    return base, vals[int(0.025 * len(vals))], vals[min(len(vals) - 1, int(0.975 * len(vals)))]

def median(xs):
    y = sorted(xs); n = len(y)
    return y[n // 2] if n % 2 else 0.5 * (y[n // 2 - 1] + y[n // 2])

def build_instances(bits, errs):
    curves = json.load(open(os.path.join(HERE, 'curves%d.json' % bits)))
    out = []
    for ci, c in enumerate(curves):
        p, a, b, r = c['p'], c['a'], c['b'], c['r']
        P = tuple(c['P'])
        if not is_prime(p): errs.append('p composite at %d bits' % bits)
        if p.bit_length() != bits: errs.append('p is not %d bits' % bits)
        if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0: errs.append('singular curve')
        if a % p == 0: errs.append('a = 0 on a declared general curve')
        if not is_prime(r): errs.append('r composite at %d bits' % bits)
        if r * r <= 16 * p: errs.append('r too small for a prime-order subgroup')
        if (P[1] * P[1] - pow(P[0], 3, p) - a * P[0] - b) % p: errs.append('P off the curve')
        if ec_mul(r, P, p, a) is not None: errs.append('[r]P != O')
        for n in c['ns']:
            if not 0 < n < r: errs.append('target scalar out of range')
            Q = ec_mul(n, P, p, a)
            if Q is None: errs.append('[n]P = O')
            out.append({'curve': ci, 'p': p, 'a': a, 'b': b, 'r': r, 'Px': P[0],
                        'Py': P[1], 'Qx': Q[0], 'Qy': Q[1], 'n': n})
    return len(curves), out

# The seed and the censor cap are derivable, and this analysis reads none of the thirty
# cycle-detection histogram columns, so they are neither shipped nor read: read_rows zeroes
# them on both paths, which makes a local run and a run from the packed blob identical.
NMAIN = 19
KEEP = [0, 1, 2, 3, 4, 5, 6] + list(range(9, NMAIN))

def maxadds_of(mt, DB, r):
    x = (2.0 ** DB) / (A * JTAB)
    return int(40 * math.sqrt(mt) * math.sqrt(1.0 + x) * math.isqrt(r)) + 100000

def dedupe(rows):
    seen = {}; clash = 0
    for row in sorted(rows):
        k = (row[0], row[1], row[2], row[3], row[4])
        if k in seen:
            if seen[k] != row: clash += 1
            continue
        seen[k] = row
    return [seen[k] for k in sorted(seen)], clash

def read_rows(inst):
    rp = os.path.join(HERE, 'runs.tsv')
    if os.path.exists(rp):
        rows = []
        for line in open(rp):
            t = line.split()
            if len(t) != NCOL: continue
            row = [int(v) for v in t]
            for q in range(NMAIN, NCOL): row[q] = 0
            rows.append(row)
        return dedupe(rows)
    blob = json.load(open(os.path.join(HERE, 'data.json')))
    d = json.loads(zlib.decompress(base64.b64decode(blob['runs'])).decode())
    rows = []
    for t in zip(*d['cols']):
        bits, mt, DB, i = t[0], t[1], t[2], t[4]
        r = inst[bits][i]['r']
        row = [0] * NCOL
        for pos, v in zip(KEEP, t): row[pos] = v
        row[7] = (i * 1000003 + bits * 61) & 0xFFFFFFFF
        row[8] = maxadds_of(mt, DB, r)
        rows.append(row)
    return dedupe(rows)

def main():
    errs = []; inst = {}; ncurves = 0
    for b in SIZES:
        k, lst = build_instances(b, errs)
        ncurves += k; inst[b] = lst
    rows, clash = read_rows(inst)
    R = {'curves_certified': ncurves,
         'targets_built_and_checked': sum(len(v) for v in inst.values()),
         'certification_errors': len(errs),
         'certification_error_examples': sorted(set(errs))[:6],
         'rows': len(rows), 'duplicate_rows_that_disagreed': clash}

    byinst = {}
    for b, lst in inst.items():
        for i, d in enumerate(lst): byinst[(b, i)] = d

    k_checked = 0; k_bad = 0; censored = 0; param_bad = 0
    cells = {}
    for row in rows:
        bits, mt, DB, emode, i, curve, ok, seed, maxadds = row[:9]
        d = byinst.get((bits, i))
        if d is None or curve != d['curve']: param_bad += 1; continue
        if seed != ((i * 1000003 + bits * 61) & 0xFFFFFFFF): param_bad += 1
        if maxadds != maxadds_of(mt, DB, d['r']): param_bad += 1
        if g(row, 'solved'):
            if g(row, 'k') % d['r'] != d['n'] % d['r'] or not ok: k_bad += 1
            k_checked += 1
        else:
            censored += 1
        cells.setdefault((bits, mt, DB, emode), []).append(row)
    R['solved_rechecked'] = k_checked
    R['scalar_mismatches'] = k_bad
    R['censored_runs'] = censored
    R['row_parameter_mismatches'] = param_bad

    ec_checked = 0; ec_bad = 0
    step = max(1, len(rows) // 240)
    for row in rows[::step]:
        if not g(row, 'solved'): continue
        d = byinst[(row[0], row[4])]
        if ec_mul(g(row, 'k') % d['r'], (d['Px'], d['Py']), d['p'], d['a']) != (d['Qx'], d['Qy']):
            ec_bad += 1
        ec_checked += 1
    R['ec_remultiplied'] = ec_checked
    R['ec_mismatches'] = ec_bad

    rbar = {b: sum(math.sqrt(d['r']) for d in l) / len(l) for b, l in inst.items()}
    cell = {}
    for key in sorted(cells):
        bits, mt, DB, emode = key
        rs = cells[key]
        cl = {}
        for row in rs:
            c = row[5]
            num, den = cl.get(c, (0.0, 0.0))
            cl[c] = (num + g(row, 'adds'), den + math.sqrt(byinst[(bits, row[4])]['r']))
        base, lo, hi = boot_ratio(sorted(cl.values()),
                                  1876 + bits * 101 + mt * 17 + DB * 7 + emode)
        x = (2.0 ** DB) / (A * JTAB)
        eg = WALKERS * (2.0 ** DB) / rbar[bits]
        cell[key] = {'bits': bits, 'mt': mt, 'DB': DB, 'emode': emode, 'x': x,
                     'n': len(rs), 'curves': len(cl), 'endgame': eg,
                     'cost': base, 'lo': lo, 'hi': hi,
                     'dps': sum(g(r_, 'dps') for r_ in rs) / len(rs),
                     'entries': sum(g(r_, 'entries') for r_ in rs) / len(rs),
                     'useless': sum(g(r_, 'useless') for r_ in rs) / len(rs),
                     'escapes': sum(g(r_, 'escapes') for r_ in rs) / len(rs),
                     'capped': sum(1 for r_ in rs if g(r_, 'capped')),
                     'censored': sum(1 for r_ in rs if not g(r_, 'solved'))}
    R['cells'] = len(cell)

    tbl = []
    for key in sorted(cell):
        bits, mt, DB, emode = key
        c = cell[key]
        sm = math.sqrt(mt); sx = math.sqrt(1.0 + c['x'])
        if emode == 2:
            m1 = C * sm + c['endgame']; m2 = m1
        else:
            m1 = C * sm * sx + c['endgame']
            m2 = C * max(sm, sx) + c['endgame']
        tbl.append([bits, mt, DB, emode, round(c['x'], 4), c['n'], c['curves'],
                    round(c['cost'], 4), round(c['lo'], 4), round(c['hi'], 4),
                    round(m1, 4), round(m2, 4), round(c['cost'] / m1, 4),
                    round(c['cost'] / m2, 4), int(c['lo'] <= m1 <= c['hi']),
                    int(c['lo'] <= m2 <= c['hi'])])
    R['cell_legend'] = ('bits m DB escape x runs curves cost_per_sqrt_r lo hi pred_compound '
                        'pred_saturate ratio_compound ratio_saturate inside_compound '
                        'inside_saturate')
    R['cell_table'] = tbl
    rnd = [t for t in tbl if t[3] == 1]
    det = [t for t in tbl if t[3] == 2]
    R['random_cells'] = len(rnd)
    R['random_consistent_with_compounding'] = sum(t[14] for t in rnd)
    R['random_consistent_with_saturating'] = sum(t[15] for t in rnd)
    R['class_functional_cells'] = len(det)
    R['class_functional_consistent_with_sqrt_m'] = sum(t[14] for t in det)

    # ---- the discriminating observable: the paired ratio at fixed m ----------
    pair = []
    for bits in SIZES:
        for mt in MTABS:
            for DB in DBS:
                kd, kr = (bits, mt, DB, 2), (bits, mt, DB, 1)
                if kd not in cells or kr not in cells: continue
                byi = {}
                for em in (2, 1):
                    for row in cells[(bits, mt, DB, em)]:
                        byi.setdefault(row[4], {})[em] = row
                cl = {}
                for i, v in byi.items():
                    if 2 in v and 1 in v:
                        cu = v[2][5]
                        num, den = cl.get(cu, (0.0, 0.0))
                        cl[cu] = (num + g(v[1], 'adds'), den + g(v[2], 'adds'))
                if not cl: continue
                base, lo, hi = boot_ratio(sorted(cl.values()), 77 + bits * 31 + mt * 13 + DB)
                x = (2.0 ** DB) / (A * JTAB)
                sm = math.sqrt(mt); sx = math.sqrt(1.0 + x)
                eg = cell[kd]['endgame']
                # the end-game term is additive and identical in both arms, so it enters the
                # ratio; at 40 bits and DB 14 it is 30 per cent of c and cannot be dropped
                p1 = (C * sm * sx + eg) / (C * sm + eg)
                p2 = (C * max(sm, sx) + eg) / (C * sm + eg)
                pair.append([bits, mt, DB, round(x, 4), len(cl), round(base, 4),
                             round(lo, 4), round(hi, 4), round(p1, 4), round(p2, 4),
                             int(lo <= p1 <= hi), int(lo <= p2 <= hi)])
                if p1 == p2: pair[-1].append(1)
                else: pair[-1].append(0)
    R['paired_legend'] = ('bits m DB x curves random_over_class_functional lo hi '
                          'pred_compound pred_saturate inside_compound inside_saturate '
                          'models_indistinguishable_here')
    R['paired_table'] = pair
    R['paired_cells'] = len(pair)
    R['paired_consistent_with_compounding'] = sum(t[10] for t in pair)
    R['paired_consistent_with_saturating'] = sum(t[11] for t in pair)
    disc = [t for t in pair if not t[12]]
    R['paired_cells_where_the_models_differ'] = len(disc)
    R['discriminating_consistent_with_compounding'] = sum(t[10] for t in disc)
    R['discriminating_consistent_with_saturating'] = sum(t[11] for t in disc)

    # ---- does the paired ratio depend on m? ----------------------------------
    dep = []
    for bits in SIZES:
        for DB in DBS:
            at = {t[1]: t for t in pair if t[0] == bits and t[2] == DB}
            if 1 in at and 16 in at:
                a1, a16 = at[1], at[16]
                overlap = not (a16[7] < a1[6] or a1[7] < a16[6])
                dep.append([bits, DB, round(a1[3], 4), a1[5], a16[5],
                            round(a16[5] / a1[5], 4), int(overlap)])
    R['ratio_vs_m_legend'] = ('bits DB x ratio_at_m1 ratio_at_m16 m16_over_m1 '
                              'intervals_overlap')
    R['ratio_vs_m'] = dep
    R['ratio_independent_of_m_in'] = sum(t[6] for t in dep)
    R['ratio_vs_m_cells'] = len(dep)

    # ---- does each arm scale as sqrt(m)? -------------------------------------
    scal = []
    for bits in SIZES:
        for DB in DBS:
            for emode in EMODES:
                base_key = (bits, 1, DB, emode)
                if base_key not in cells: continue
                for mt in MTABS:
                    k = (bits, mt, DB, emode)
                    if k not in cells: continue
                    byi = {}
                    for kk, tag in ((k, 'a'), (base_key, 'b')):
                        for row in cells[kk]: byi.setdefault(row[4], {})[tag] = row
                    cl = {}
                    for i, v in byi.items():
                        if 'a' in v and 'b' in v:
                            cu = v['a'][5]
                            num, den = cl.get(cu, (0.0, 0.0))
                            cl[cu] = (num + g(v['a'], 'adds'), den + g(v['b'], 'adds'))
                    if not cl: continue
                    base, lo, hi = boot_ratio(sorted(cl.values()),
                                              555 + bits * 31 + DB * 7 + mt + emode)
                    scal.append([bits, DB, emode, mt, len(cl), round(base, 4),
                                 round(lo, 4), round(hi, 4), round(math.sqrt(mt), 4),
                                 int(lo <= math.sqrt(mt) <= hi)])
    R['scaling_legend'] = ('bits DB escape m curves cost_over_m1 lo hi sqrt_m inside_sqrt_m')
    R['scaling_table'] = scal
    R['scaling_cells'] = len([t for t in scal if t[3] != 1])
    R['scaling_consistent_with_sqrt_m'] = sum(t[9] for t in scal if t[3] != 1)

    book = {}
    for key in sorted(cell):
        c = cell[key]
        book['%d_m%d_DB%d_e%d' % key] = [round(c['dps'], 1), round(c['entries'], 1),
                                         round(c['useless'], 2), round(c['escapes'], 1),
                                         c['capped'], c['censored']]
    R['bookkeeping_legend'] = 'dps entries useless escapes capped_runs censored_runs'
    R['bookkeeping'] = book
    R['constants'] = {'A': A, 'J': JTAB, 'walkers': WALKERS, 'trail_cap_multiplier': CAPM,
                      'escape_lags': ESCW, 'c_asymptotic': round(C, 6),
                      'censor_cap': '40*sqrt(m)*sqrt(1+x)*sqrt(r) + 100000'}

    flat = {k: v for k, v in R.items() if not isinstance(v, (dict, list))}
    for t in tbl:
        flat['cost_%d_m%d_DB%d_e%d' % (t[0], t[1], t[2], t[3])] = t[7]
    for t in pair:
        flat['pair_%d_m%d_DB%d' % (t[0], t[1], t[2])] = t[5]
    for t in dep:
        flat['ratio_m16_over_m1_%d_DB%d' % (t[0], t[1])] = t[5]
    for t in scal:
        if t[3] != 1:
            flat['scale_%d_DB%d_e%d_m%d' % (t[0], t[1], t[2], t[3])] = t[5]

    sys.stdout.write(json.dumps(R, indent=1, sort_keys=True) + '\n')
    sys.stdout.write('ECDLP_RESULT_JSON: ' + json.dumps(flat, sort_keys=True) + '\n')

main()

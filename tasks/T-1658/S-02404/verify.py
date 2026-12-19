#!/usr/bin/env python3
"""T-1658 verifier.

Order-6 class walk (A = 6) on certified prime-order j = 0 curves y^2 = x^3 + b over F_p
with p = 1 mod 3 and r = 1 mod 3, order certified through the CM relation 4p = t^2 + 3v^2
and the endomorphism phi(x, y) = (beta*x, y) = [lambda]P with lambda^2 + lambda + 1 = 0
mod r.  Jump table J = 256, 16 walkers, cycle-detection lags 2 to 4, deterministic escape
index+1 mod J, trail cap 8*2^DB steps per walker, censor cap 30*sqrt(r/6) additions,
DB = round(log2(sqrt(r/6)/c0)) for c0 in {800, 1600, 3200, 6400} at 40, 44 and 48 bits.
The random different-jump escape runs on the identical instances as a control.

The question is whether c0 = 3200 sits at an optimum.  A parameter-free prediction is
available before any fitting: T-1718 / S-02241 and T-1660 / S-02395 give, for an escape
that is a function of the class,

    additions / sqrt(r/6) = sqrt(pi/(2A)) * sqrt(6) + w * 2^DB * sqrt(6) / sqrt(r)
                          = 1.2533 + 16 * 2^DB * sqrt(6) / sqrt(r)

with no dependence on x = 2^DB/(A*J), and the same with an extra factor sqrt(1+x) for an
escape that is not.  Both are tested here, neither is fitted.

Deterministic, standard library only.  The last stdout line repeats a flat headline after
ECDLP_RESULT_JSON:.
"""
import base64, json, math, os, random, sys, zlib

HERE = os.path.dirname(os.path.abspath(__file__))
A = 6
JTAB = 256
WALKERS = 16
CAPM = 8
ESCW = 4
C0S = (800, 1600, 3200, 6400)
SIZES = (40, 44, 48)
EMODES = (2, 1)
C0 = math.sqrt(math.pi / (2 * A)) * math.sqrt(6)      # in units of sqrt(r/6)
NCOL = 49
BOOT = 2000
FIELDS = 'solved k adds dps entries useless escapes capped restarts degen'.split()
LAGS = tuple(range(2, 17))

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

def isqrt(n):
    return math.isqrt(n)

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

def lagdet(row, lag):
    return row[9 + 10 + (lag - 2)]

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

def load_curves(bits):
    """Curve parameters and target scalars as data; every point is recomputed here."""
    return json.load(open(os.path.join(HERE, 'curves%d.json' % bits)))

def build_instances(bits, errs):
    """Certify one curve file and build that size's instances from it."""
    curves = load_curves(bits)
    out = []
    for ci, c in enumerate(curves):
        p, b, r, beta, lam = c['p'], c['b'], c['r'], c['beta'], c['lam']
        P = tuple(c['P'])
        if not is_prime(p): errs.append('p composite at %d bits' % bits)
        if p.bit_length() != bits: errs.append('p is not %d bits' % bits)
        if p % 3 != 1: errs.append('p is not 1 mod 3')
        if b % p == 0: errs.append('singular curve b = 0')
        if not is_prime(r): errs.append('r composite at %d bits' % bits)
        if r % 3 != 1: errs.append('r is not 1 mod 3')
        if r <= 4 * isqrt(p): errs.append('r too small for a prime-order subgroup')
        # the CM relation that certifies the order of a j = 0 curve
        t = p + 1 - r
        rem = 4 * p - t * t
        v = isqrt(rem // 3) if rem >= 0 and rem % 3 == 0 else -1
        if v < 0 or 3 * v * v != rem:
            errs.append('4p = t^2 + 3v^2 fails, order not CM-certified')
        if (P[1] * P[1] - pow(P[0], 3, p) - b) % p: errs.append('P off the curve')
        if ec_mul(r, P, p, 0) is not None: errs.append('[r]P != O')
        if pow(beta, 3, p) != 1 or beta == 1: errs.append('beta not a primitive cube root')
        if (lam * lam + lam + 1) % r: errs.append('lam not a root of x^2 + x + 1 mod r')
        if ec_mul(lam, P, p, 0) != (beta * P[0] % p, P[1]): errs.append('phi(P) != [lam]P')
        for n in c['ns']:
            if not 0 < n < r: errs.append('target scalar out of range')
            Q = ec_mul(n, P, p, 0)
            if Q is None: errs.append('[n]P = O')
            out.append({'curve': ci, 'p': p, 'b': b, 'r': r, 'beta': beta, 'lam': lam,
                        'Px': P[0], 'Py': P[1], 'Qx': Q[0], 'Qy': Q[1], 'n': n})
    return len(curves), out

KEEP = [0, 1, 2, 3, 4, 5] + list(range(9, NCOL))   # DB, seed and cap are derivable

def dedupe(rows):
    seen = {}
    clash = 0
    for row in sorted(rows):
        k = (row[0], row[1], row[2], row[3])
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
            if len(t) == NCOL: rows.append([int(v) for v in t])
        return dedupe(rows)
    blob = json.load(open(os.path.join(HERE, 'data.json')))
    d = json.loads(zlib.decompress(base64.b64decode(blob['runs'])).decode())
    rows = []
    for t in zip(*d['cols']):
        bits, c0, i = t[0], t[1], t[3]
        r = inst[bits][i]['r']
        row = [0] * NCOL
        for pos, v in zip(KEEP, t): row[pos] = v
        row[6] = round(math.log2(math.sqrt(r / 6) / c0))
        row[7] = (i * 1000003 + bits * 61) & 0xFFFFFFFF
        row[8] = 30 * isqrt(r // 6)
        rows.append(row)
    return dedupe(rows)

def analyse():
    R = {}
    errs = []
    inst = {}; ncurves = 0
    for b in SIZES:
        k, lst = build_instances(b, errs)
        ncurves += k; inst[b] = lst
    rows, clash = read_rows(inst)
    R['curves_certified'] = ncurves
    R['targets_built_and_checked'] = sum(len(v) for v in inst.values())
    R['certification_errors'] = len(errs)
    R['certification_error_examples'] = sorted(set(errs))[:6]
    R['rows'] = len(rows)
    R['duplicate_rows_that_disagreed'] = clash

    byinst = {}
    for b, lst in inst.items():
        for i, d in enumerate(lst): byinst[(b, i)] = d

    k_checked = 0; k_bad = 0; censored = 0; param_bad = 0
    cells = {}
    for row in rows:
        bits, c0, emode, i, curve, ok, DB, seed, maxadds = row[:9]
        d = byinst.get((bits, i))
        if d is None or curve != d['curve']: param_bad += 1; continue
        if DB != round(math.log2(math.sqrt(d['r'] / 6) / c0)): param_bad += 1
        if seed != ((i * 1000003 + bits * 61) & 0xFFFFFFFF): param_bad += 1
        if maxadds != 30 * isqrt(d['r'] // 6): param_bad += 1
        if g(row, 'solved'):
            if g(row, 'k') % d['r'] != d['n'] % d['r'] or not ok: k_bad += 1
            k_checked += 1
        else:
            censored += 1
        cells.setdefault((bits, c0, emode), []).append(row)
    R['solved_rechecked_against_the_planted_scalar'] = k_checked
    R['scalar_mismatches'] = k_bad
    R['censored_runs'] = censored
    R['row_parameter_mismatches'] = param_bad

    ec_checked = 0; ec_bad = 0
    step = max(1, len(rows) // 240)
    for row in rows[::step]:
        if not g(row, 'solved'): continue
        d = byinst[(row[0], row[3])]
        if ec_mul(g(row, 'k') % d['r'], (d['Px'], d['Py']), d['p'], 0) != (d['Qx'], d['Qy']):
            ec_bad += 1
        ec_checked += 1
    R['ec_remultiplied'] = ec_checked
    R['ec_mismatches'] = ec_bad

    rbar = {b: sum(math.sqrt(d['r'] / 6) for d in l) / len(l) for b, l in inst.items()}
    cell = {}
    for key in sorted(cells):
        bits, c0, emode = key
        rs = cells[key]
        cl = {}
        for row in rs:
            c = row[4]
            num, den = cl.get(c, (0.0, 0.0))
            cl[c] = (num + g(row, 'adds'), den + math.sqrt(byinst[(bits, row[3])]['r'] / 6))
        base, lo, hi = boot_ratio(sorted(cl.values()), 1658 + bits * 101 + c0 + emode)
        DB = rs[0][6]
        x = (2.0 ** DB) / (A * JTAB)
        eg = WALKERS * (2.0 ** DB) / rbar[bits]   # w*2^DB additions, in units of sqrt(r/6)
        lagsum = {lag: sum(lagdet(row, lag) for row in rs) for lag in LAGS}
        tot_adds = sum(g(row, 'adds') for row in rs)
        cell[key] = {
            'bits': bits, 'c0': c0, 'emode': emode, 'DB': DB, 'x': x, 'n': len(rs),
            'curves': len(cl), 'endgame': eg,
            'cost': base, 'lo': lo, 'hi': hi,
            'median_of_ratios': median([g(row, 'adds') / math.sqrt(byinst[(bits, row[3])]['r'] / 6)
                                       for row in rs]),
            'dps': sum(g(r_, 'dps') for r_ in rs) / len(rs),
            'entries': sum(g(r_, 'entries') for r_ in rs) / len(rs),
            'useless': sum(g(r_, 'useless') for r_ in rs) / len(rs),
            'escapes': sum(g(r_, 'escapes') for r_ in rs) / len(rs),
            'cap_restarts_per_solve': sum(g(r_, 'capped') for r_ in rs) / len(rs),
            'walker_starts_plus_cap_restarts': sum(g(r_, 'restarts') for r_ in rs) / len(rs),
            'censored': sum(1 for r_ in rs if not g(r_, 'solved')),
            'degen': sum(g(r_, 'degen') for r_ in rs),
            'cycles_per_1e5_by_lag': {lag: 1e5 * lagsum[lag] / tot_adds for lag in LAGS
                                      if lagsum[lag]},
        }
    R['cells'] = len(cell)
    return R, cell, cells, inst, rbar

def main():
    R, cell, cells, inst, rbar = analyse()

    # ---- the realised DB table, and the prediction per cell --------------------
    tbl = []
    for key in sorted(cell):
        bits, c0, emode = key
        c = cell[key]
        p_free = C0 + c['endgame']
        p_sqrt = C0 * math.sqrt(1.0 + c['x']) + c['endgame']
        tbl.append([bits, c0, emode, c['DB'], round(c['x'], 4), c['n'], c['curves'],
                    round(c['cost'], 4), round(c['lo'], 4), round(c['hi'], 4),
                    round(p_free, 4), round(p_sqrt, 4),
                    round(c['cost'] / p_free, 4), round(c['cost'] / p_sqrt, 4),
                    int(c['lo'] <= p_free <= c['hi']), int(c['lo'] <= p_sqrt <= c['hi'])])
    R['cell_legend'] = ('bits c0 escape DB x runs curves cost_per_sqrt_r_over_6 lo hi '
                        'pred_xfree pred_sqrt1px ratio_xfree ratio_sqrt inside_xfree inside_sqrt')
    R['cell_table'] = tbl
    det = [t for t in tbl if t[2] == 2]
    rnd = [t for t in tbl if t[2] == 1]
    R['deterministic_cells'] = len(det)
    R['deterministic_consistent_with_xfree'] = sum(t[14] for t in det)
    R['deterministic_consistent_with_sqrt'] = sum(t[15] for t in det)
    R['random_cells'] = len(rnd)
    R['random_consistent_with_xfree'] = sum(t[14] for t in rnd)
    R['random_consistent_with_sqrt'] = sum(t[15] for t in rnd)

    # ---- the question asked: is c0 = 3200 an optimum? -------------------------
    ratio = []
    for bits in SIZES:
        for emode in EMODES:
            base_key = (bits, 3200, emode)
            if base_key not in cells: continue
            for c0 in C0S:
                k = (bits, c0, emode)
                if k not in cells: continue
                byi = {}
                for kk, tag in ((k, 'a'), (base_key, 'b')):
                    for row in cells[kk]: byi.setdefault(row[3], {})[tag] = row
                cl = {}
                for i, v in byi.items():
                    if 'a' in v and 'b' in v:
                        cu = v['a'][4]
                        num, den = cl.get(cu, (0.0, 0.0))
                        cl[cu] = (num + g(v['a'], 'adds'), den + g(v['b'], 'adds'))
                if not cl: continue
                base, lo, hi = boot_ratio(sorted(cl.values()), 3200 + bits * 31 + c0 + emode)
                ratio.append([bits, c0, emode, cell[k]['DB'], len(cl), round(base, 4),
                              round(lo, 4), round(hi, 4), int(lo <= 1.0 <= hi)])
    R['ratio_to_c0_3200_legend'] = ('bits c0 escape DB curves cost_over_c0_3200 lo hi '
                                    'indistinguishable_from_3200')
    R['ratio_to_c0_3200'] = ratio

    opt = {}
    for bits in SIZES:
        for emode in EMODES:
            ks = [k for k in cell if k[0] == bits and k[2] == emode]
            if not ks: continue
            best = min(ks, key=lambda k: cell[k]['cost'])
            worst = max(ks, key=lambda k: cell[k]['cost'])
            opt['%d_emode%d' % (bits, emode)] = {
                'best_c0': best[1], 'best_DB': cell[best]['DB'],
                'best_cost': round(cell[best]['cost'], 4),
                'worst_c0': worst[1], 'worst_cost': round(cell[worst]['cost'], 4),
                'spread_percent': round(100 * (cell[worst]['cost'] / cell[best]['cost'] - 1), 2),
                'sweep': [[k[1], cell[k]['DB'], round(cell[k]['cost'], 4),
                           round(cell[k]['lo'], 4), round(cell[k]['hi'], 4)]
                          for k in sorted(ks, key=lambda k: k[1])]}
    R['optimum'] = opt

    # ---- bookkeeping the task asks for ---------------------------------------
    book = {}
    for key in sorted(cell):
        c = cell[key]
        book['%d_%d_e%d' % key] = {
            'DB': c['DB'],
            'dps_per_solve': round(c['dps'], 1),
            'table_entries': round(c['entries'], 1),
            'useless_collisions': round(c['useless'], 2),
            'escapes_per_solve': round(c['escapes'], 1),
            'cap_restarts_per_solve': round(c['cap_restarts_per_solve'], 3),
            'walker_starts_plus_cap_restarts': round(c['walker_starts_plus_cap_restarts'], 3),
            'censored': c['censored'], 'degenerate_additions': c['degen'],
            'cycles_per_1e5_additions_by_lag':
                {str(k): round(v, 4) for k, v in sorted(c['cycles_per_1e5_by_lag'].items())}}
    R['bookkeeping'] = book
    R['max_cap_restarts_per_solve'] = max(c['cap_restarts_per_solve'] for c in cell.values())
    R['max_censored_in_a_cell'] = max(c['censored'] for c in cell.values())

    R['constants'] = {'A': A, 'J': JTAB, 'walkers': WALKERS,
                      'trail_cap_steps_per_walker_over_2_to_DB': CAPM,
                      'escape_lags': ESCW, 'censor_cap_sqrt_r_over_6': 30,
                      'c_asymptotic_in_units_of_sqrt_r_over_6': round(C0, 6),
                      'DB_rule': 'round(log2(sqrt(r/6)/c0))'}
    R['realised_DB'] = {'%d_%d' % (bits, c0): cell[(bits, c0, 2)]['DB']
                        for bits in SIZES for c0 in C0S if (bits, c0, 2) in cell}

    flat = {k: v for k, v in R.items() if not isinstance(v, (dict, list))}
    for t in tbl:
        tag = '%d_%d_e%d' % (t[0], t[1], t[2])
        flat['cost_' + tag] = t[7]
        flat['ratio_xfree_' + tag] = t[12]
    for t in ratio:
        flat['to3200_%d_%d_e%d' % (t[0], t[1], t[2])] = t[5]
    for k, v in opt.items():
        flat['best_c0_' + k] = v['best_c0']
        flat['spread_percent_' + k] = v['spread_percent']
    for k, v in R['realised_DB'].items():
        flat['DB_' + k] = v

    sys.stdout.write(json.dumps(R, indent=1, sort_keys=True) + '\n')
    sys.stdout.write('ECDLP_RESULT_JSON: ' + json.dumps(flat, sort_keys=True) + '\n')

main()

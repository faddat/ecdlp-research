#!/usr/bin/env python3
"""T-1660 verifier.

Negation-map DP walk (A = 2), jump table J = 256, cycle-escape lags 2 to 4, trail cap
40*2^DB additions without a distinguished point, overall cap 30*sqrt(r).  DB in
{6,8,10,12,14} at 44 bits and {8,10,12,14,16} at 48 bits.  Two escape rules on the
identical instances, identical jump tables and identical walker starts:

  emode 2   deterministic   next jump index is (i0 + 1) mod J, consuming no randomness
  emode 1   random          a uniform index among the J - 1 others

Primary curve set: the T-1596 parameters, re-certified here from their own numbers.
Second, independent curve family: locally generated curves with a != 0, 44 bits, which
the order-6 automorphism does not act on, as a check that nothing depends on j = 0.

Two predictions fixed before the grid ran, neither with a free parameter:

  deterministic   cost = c*sqrt(r) + w*2^DB            c = sqrt(pi/(2A)) = 0.8862
  random          cost = c*sqrt(1+x)*sqrt(r) + w*2^DB  x = 2^DB/(A*J), w = 16 walkers

The sqrt(1+x) factor prices trail merges that an escape destroys when the escape is not
a function of the class; (i0 + 1) mod J is a function of the class, so the deterministic
arm is predicted to be free of x.  The additive w*2^DB is the end-game term of T-1794.
Also tested is the published fit 0.93*(1 + 0.3*x), which was measured over 0.25 <= x <= 4
and which this grid extends to x = 128.

Deterministic, standard library only.  No parameter is fitted before a prediction is
tested.  The last stdout line repeats a flat headline after ECDLP_RESULT_JSON:.
"""
import base64, json, math, os, random, sys, zlib

HERE = os.path.dirname(os.path.abspath(__file__))
A = 2
JTAB = 256
WALKERS = 16
CAPM = 40
ESCW = 4
C0 = math.sqrt(math.pi / (2 * A))
NCOL = 49
BOOT = 2000
EMODES = (2, 1)
FIELDS = ('solved k adds dps entries useless escapes capped restarts degen').split()
TARGETS_PER_CURVE = 11
# The second curve family is analysed at the two extreme DB and one in the middle, the
# cells that pack.py ships, so a local run and a sandbox run see exactly the same rows.
ARMS = (
    ('t1596_j0', 'runs.tsv', (44, 48), True, None),
    ('general_a_nonzero', 'runs_general44.tsv', (44,), False, (6, 10, 14)),
)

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

KEEP = [0, 1, 2, 3, 4, 5] + list(range(9, NCOL))   # r, seed and maxadds are derivable

def dedupe(rows):
    """One row per (bits, DB, escape, instance).  The engine is deterministic given those
    four, so a repeated row is byte-identical and dropping it changes nothing; a repeated
    row that is not identical is counted and reported."""
    seen = {}
    clashes = 0
    for row in sorted(rows):
        k = (row[0], row[1], row[2], row[3])
        if k in seen:
            if seen[k] != row: clashes += 1
            continue
        seen[k] = row
    DEDUPE_CLASHES.append(clashes)
    return [seen[k] for k in sorted(seen)]

DEDUPE_CLASHES = []

def read_rows(runs_name, inst, keep_db=None):
    """Rows of one arm, from the plain run file or from the packed blob.  The three
    derivable columns are rebuilt here, so a packed row cannot disagree with the design."""
    rp = os.path.join(HERE, runs_name)
    if os.path.exists(rp):
        rows = []
        for line in open(rp):
            t = line.split()
            if len(t) != NCOL: continue
            if keep_db is not None and int(t[1]) not in keep_db: continue
            rows.append([int(v) for v in t])
        return dedupe(rows)
    blob = json.load(open(os.path.join(HERE, 'data.json')))
    raw = zlib.decompress(base64.b64decode(blob[runs_name.replace('.tsv', '')]))
    d = json.loads(raw.decode())
    rows = []
    for t in zip(*d['cols']):
        bits, i = t[0], t[3]
        if keep_db is not None and t[1] not in keep_db: continue
        r = inst[bits][i]['r']
        row = [0] * NCOL
        for pos, v in zip(KEEP, t): row[pos] = v
        row[6] = r
        row[7] = (i * 1000003 + bits * 61) & 0xFFFFFFFF
        row[8] = 30 * math.isqrt(r)
        rows.append(row)
    return dedupe(rows)

def boot_ratio(clusters, seed):
    """Paired cluster bootstrap of a ratio of sums over pre-reduced (num, den) clusters."""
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

def g(row, name):
    return row[9 + FIELDS.index(name)]

M64 = (1 << 64) - 1
def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & M64
    z = x
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)

def build_instances(bits, j0, errs):
    """Certify one curve file and build the instances of that size from it.

    For the j = 0 arm the target scalars are a published function of (bits, curve index,
    target index), so the verifier derives them rather than reading them; for the second
    family the scalars are shipped and only the point [n]P is recomputed.  Either way Q is
    computed here, never taken from a file."""
    name = 'curves%d.json' % bits if j0 else 'curves_general%d.json' % bits
    curves = json.load(open(os.path.join(HERE, name)))
    out = []
    for ci, c in enumerate(curves):
        p, b, r = c['p'], c['b'], c['r']
        a = 0 if j0 else c['a']
        P = tuple(c['P'])
        if not is_prime(p): errs.append('p composite at %d bits' % bits)
        if p.bit_length() != bits: errs.append('p is not %d bits' % bits)
        if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
            errs.append('singular curve at %d bits' % bits)
        if not is_prime(r): errs.append('r composite at %d bits' % bits)
        if r * r <= 16 * p: errs.append('r too small for a prime-order subgroup')
        if (P[1] * P[1] - pow(P[0], 3, p) - a * P[0] - b) % p: errs.append('P off curve')
        if ec_mul(r, P, p, a) is not None: errs.append('[r]P != O at %d bits' % bits)
        if j0:
            be, la = c['beta'], c['lam']
            if pow(be, 3, p) != 1 or be == 1: errs.append('beta not a primitive cube root')
            if pow(la, 3, r) != 1 or la == 1: errs.append('lam not a primitive cube root')
            if ec_mul(la, P, p, a) != (be * P[0] % p, P[1]): errs.append('phi(P) != [lam]P')
            ns = [1 + splitmix64(bits * 1000003 + ci * 7919 + k * 131071) % (r - 1)
                  for k in range(TARGETS_PER_CURVE)]
        else:
            if a % p == 0: errs.append('a = 0 on a declared general curve')
            ns = c['ns']
        for n in ns:
            if not 0 < n < r: errs.append('target scalar out of range')
            Q = ec_mul(n, P, p, a)
            if Q is None: errs.append('[n]P = O')
            out.append({'curve': ci, 'p': p, 'a': a, 'b': b, 'r': r, 'Px': P[0],
                        'Py': P[1], 'Qx': Q[0], 'Qy': Q[1], 'n': n})
    return len(curves), out

def analyse(rows, inst, label, ec_sample):
    """Per-cell cost in units of sqrt(r), clustered by curve, plus row-level integrity."""
    byinst = {}
    for bits, lst in inst.items():
        for i, d in enumerate(lst): byinst[(bits, i)] = d
    out = {'label': label, 'rows': len(rows)}
    k_checked = 0; k_bad = 0; unsolved = 0; capped = 0; param_bad = 0
    cells = {}
    for row in rows:
        bits, DB, emode, i, curve, ok, r, seed, maxadds = row[:9]
        d = byinst.get((bits, i))
        if d is None or r != d['r'] or curve != d['curve']: param_bad += 1; continue
        if seed != ((i * 1000003 + bits * 61) & 0xFFFFFFFF): param_bad += 1
        if maxadds != 30 * math.isqrt(d['r']): param_bad += 1
        if g(row, 'solved'):
            if g(row, 'k') % d['r'] != d['n'] % d['r'] or not ok: k_bad += 1
            k_checked += 1
        else:
            unsolved += 1
        if g(row, 'capped'): capped += 1
        cells.setdefault((bits, DB, emode), []).append(row)
    out['solved_rechecked'] = k_checked
    out['scalar_mismatches'] = k_bad
    out['unsolved_rows'] = unsolved
    out['rows_with_a_trail_cap_restart'] = capped
    out['row_parameter_mismatches'] = param_bad
    out['duplicate_rows_that_disagreed'] = DEDUPE_CLASHES[-1] if DEDUPE_CLASHES else 0

    ec_checked = 0; ec_bad = 0
    step = max(1, len(rows) // ec_sample) if ec_sample else 0
    for row in (rows[::step] if step else []):
        if not g(row, 'solved'): continue
        d = byinst[(row[0], row[3])]
        if ec_mul(g(row, 'k') % d['r'], (d['Px'], d['Py']), d['p'], d['a']) != (d['Qx'], d['Qy']):
            ec_bad += 1
        ec_checked += 1
    out['ec_remultiplied'] = ec_checked
    out['ec_mismatches'] = ec_bad

    rbar = {b: sum(math.sqrt(d['r']) for d in l) / len(l) for b, l in inst.items()}
    cell = {}
    for key in sorted(cells):
        bits, DB, emode = key
        rs = cells[key]
        cl = {}
        for row in rs:
            c = row[4]
            num, den = cl.get(c, (0.0, 0.0))
            cl[c] = (num + g(row, 'adds'), den + math.sqrt(row[6]))
        base, lo, hi = boot_ratio(sorted(cl.values()), 1660 + bits * 101 + DB * 7 + emode)
        per = [g(row, 'adds') / math.sqrt(row[6]) for row in rs]
        cell[key] = {
            'bits': bits, 'DB': DB, 'emode': emode, 'n': len(rs), 'curves': len(cl),
            'x': (2.0 ** DB) / (A * JTAB),
            'endgame': WALKERS * (2.0 ** DB) / rbar[bits],
            'cost': base, 'lo': lo, 'hi': hi,
            'mean_of_ratios': sum(per) / len(per), 'median_of_ratios': median(per),
            'dps': sum(g(r_, 'dps') for r_ in rs) / len(rs),
            'entries': sum(g(r_, 'entries') for r_ in rs) / len(rs),
            'useless': sum(g(r_, 'useless') for r_ in rs) / len(rs),
            'escapes': sum(g(r_, 'escapes') for r_ in rs) / len(rs),
            'restarts': sum(g(r_, 'restarts') for r_ in rs) / len(rs),
            'degen': sum(g(r_, 'degen') for r_ in rs),
            'escapes_per_1e4_additions': 1e4 * sum(g(r_, 'escapes') for r_ in rs)
                                         / sum(g(r_, 'adds') for r_ in rs),
            'useless_share_of_dps': (sum(g(r_, 'useless') for r_ in rs)
                                     / max(1, sum(g(r_, 'dps') for r_ in rs))),
            'capped': sum(1 for r_ in rs if g(r_, 'capped')),
            'unsolved': sum(1 for r_ in rs if not g(r_, 'solved')),
        }
    out['cells'] = len(cell)
    return out, cell, cells

def predictions(cell):
    det = []; rnd = []
    for key in sorted(cell):
        bits, DB, emode = key
        c = cell[key]
        x, eg = c['x'], c['endgame']
        p_det = C0 + eg
        p_sqrt = C0 * math.sqrt(1.0 + x) + eg
        p_lin = 0.93 * (1.0 + 0.3 * x) + eg
        head = [bits, DB, round(x, 4), c['n'], c['curves'], round(c['cost'], 4),
                round(c['lo'], 4), round(c['hi'], 4)]
        if emode == 2:
            det.append(head + [round(p_det, 4), round(c['cost'] / p_det, 4),
                               round((c['cost'] - eg) / C0, 4),
                               int(c['lo'] <= p_det <= c['hi'])])
        else:
            rnd.append(head + [round(p_sqrt, 4), round(p_lin, 4),
                               round(c['cost'] / p_sqrt, 4), round(c['cost'] / p_lin, 4),
                               int(c['lo'] <= p_sqrt <= c['hi']),
                               int(c['lo'] <= p_lin <= c['hi'])])
    return det, rnd

def paired(cell, cells):
    """Random over deterministic on the identical instances, clustered by curve."""
    tbl = []
    for bits in sorted(set(k[0] for k in cell)):
        for DB in sorted(set(k[1] for k in cell if k[0] == bits)):
            kd, kr = (bits, DB, 2), (bits, DB, 1)
            if kd not in cells or kr not in cells: continue
            byi = {}
            for em in (2, 1):
                for row in cells[(bits, DB, em)]:
                    byi.setdefault((row[4], row[3]), {})[em] = row
            cl = {}
            for (c, i), v in byi.items():
                if 2 in v and 1 in v:
                    num, den = cl.get(c, (0.0, 0.0))
                    cl[c] = (num + g(v[1], 'adds'), den + g(v[2], 'adds'))
            if not cl: continue
            base, lo, hi = boot_ratio(sorted(cl.values()), 990 + bits * 31 + DB)
            x = (2.0 ** DB) / (A * JTAB)
            tbl.append([bits, DB, round(x, 4), len(cl), round(base, 4), round(lo, 4),
                        round(hi, 4), round(math.sqrt(1.0 + x), 4),
                        round(1.0 + 0.3 * x, 4),
                        int(lo <= math.sqrt(1.0 + x) <= hi),
                        int(lo <= 1.0 + 0.3 * x <= hi)])
    return tbl

def across_db(cells, cell_endgame, emode, seed0):
    """Paired cost ratio between the extreme DB of one size, on the identical instances.

    Under an x-free law this ratio is 1 up to the end-game term; under sqrt(1+x) it is
    sqrt((1+x_hi)/(1+x_lo)); under the published linear fit it is (1+0.3 x_hi)/(1+0.3 x_lo).
    """
    tbl = []
    for bits in sorted(set(k[0] for k in cells if k[2] == emode)):
        dbs = sorted(k[1] for k in cells if k[0] == bits and k[2] == emode)
        if len(dbs) < 2: continue
        lo_db, hi_db = dbs[0], dbs[-1]
        byi = {}
        for db in (lo_db, hi_db):
            for row in cells[(bits, db, emode)]:
                byi.setdefault((row[4], row[3]), {})[db] = row
        cl = {}
        for (c, i), v in byi.items():
            if lo_db in v and hi_db in v:
                num, den = cl.get(c, (0.0, 0.0))
                cl[c] = (num + g(v[hi_db], 'adds'), den + g(v[lo_db], 'adds'))
        if not cl: continue
        base, lo, hi = boot_ratio(sorted(cl.values()), seed0 + bits)
        xl = (2.0 ** lo_db) / (A * JTAB); xh = (2.0 ** hi_db) / (A * JTAB)
        egl = cell_endgame[(bits, lo_db, emode)]; egh = cell_endgame[(bits, hi_db, emode)]
        p_free = (C0 + egh) / (C0 + egl)
        p_sqrt = (C0 * math.sqrt(1 + xh) + egh) / (C0 * math.sqrt(1 + xl) + egl)
        p_lin = (0.93 * (1 + 0.3 * xh) + egh) / (0.93 * (1 + 0.3 * xl) + egl)
        tbl.append([bits, lo_db, hi_db, len(cl), round(base, 4), round(lo, 4), round(hi, 4),
                    round(p_free, 4), round(p_sqrt, 4), round(p_lin, 4),
                    int(lo <= p_free <= hi), int(lo <= p_sqrt <= hi),
                    int(lo <= p_lin <= hi)])
    return tbl

def main():
    R = {}
    arm_cell = {}; arm_cells = {}
    for label, runs_name, sizes, j0, keep_db in ARMS:
        if not (os.path.exists(os.path.join(HERE, runs_name))
                or os.path.exists(os.path.join(HERE, 'data.json'))):
            continue
        errs = []
        inst = {}; nc = 0
        try:
            for b in sizes:
                k, lst = build_instances(b, j0, errs)
                nc += k; inst[b] = lst
            rows = read_rows(runs_name, inst, keep_db)
        except (OSError, KeyError):
            continue
        info, cell, cells = analyse(rows, inst, label, 200 if j0 else 80)
        info['curves_certified'] = nc
        info['targets_built_and_checked'] = sum(len(v) for v in inst.values())
        info['target_scalars_derived_from_the_rule'] = (
            sum(len(v) for v in inst.values()) if j0 else 0)
        info['certification_errors'] = len(errs)
        info['certification_error_examples'] = sorted(set(errs))[:6]
        R['arm_' + label] = info
        arm_cell[label] = cell; arm_cells[label] = cells

    prim = 't1596_j0'
    cell, cells = arm_cell.get(prim, {}), arm_cells.get(prim, {})
    det, rnd = predictions(cell)
    R['deterministic_legend'] = ('bits DB x n curves cost_per_sqrt_r lo hi pred_c_plus_endgame '
                                 'ratio implied_c inside')
    R['deterministic_table'] = det
    R['random_legend'] = ('bits DB x n curves cost_per_sqrt_r lo hi pred_sqrt1px pred_linear '
                          'ratio_sqrt ratio_linear inside_sqrt inside_linear')
    R['random_table'] = rnd
    R['deterministic_cells'] = len(det)
    R['deterministic_consistent'] = sum(t[-1] for t in det)
    R['deterministic_implied_c_min'] = min((t[10] for t in det), default=None)
    R['deterministic_implied_c_max'] = max((t[10] for t in det), default=None)
    R['random_cells'] = len(rnd)
    R['random_consistent_sqrt'] = sum(t[-2] for t in rnd)
    R['random_consistent_linear'] = sum(t[-1] for t in rnd)
    R['random_worst_linear_ratio'] = min((t[12] for t in rnd), default=None)

    tbl = paired(cell, cells)
    R['paired_legend'] = ('bits DB x curves random_over_deterministic lo hi pred_sqrt1px '
                          'pred_linear inside_sqrt inside_linear')
    R['paired_table'] = tbl
    R['paired_consistent_sqrt'] = sum(t[-2] for t in tbl)
    R['paired_consistent_linear'] = sum(t[-1] for t in tbl)
    R['paired_cells'] = len(tbl)

    eg = {k: v['endgame'] for k, v in cell.items()}
    R['across_db_legend'] = ('bits DB_lo DB_hi curves cost_hi_over_lo lo hi '
                            'pred_xfree_with_endgame pred_sqrt pred_linear inside_xfree inside_sqrt inside_linear')
    R['across_db_deterministic'] = across_db(cells, eg, 2, 4400)
    R['across_db_random'] = across_db(cells, eg, 1, 5500)
    sec_cell = arm_cell.get('general_a_nonzero', {})
    sec_cells = arm_cells.get('general_a_nonzero', {})
    eg2 = {k: v['endgame'] for k, v in sec_cell.items()}
    R['across_db_deterministic_general_curves'] = across_db(sec_cells, eg2, 2, 6600)
    R['across_db_random_general_curves'] = across_db(sec_cells, eg2, 1, 7700)

    opt = {}
    for bits in sorted(set(k[0] for k in cell)):
        for emode in EMODES:
            ks = [k for k in cell if k[0] == bits and k[2] == emode]
            if not ks: continue
            best = min(ks, key=lambda k: cell[k]['cost'])
            opt['%d_emode%d' % (bits, emode)] = {
                'best_DB': best[1], 'best_cost': round(cell[best]['cost'], 4),
                'sweep': [[k[1], round(cell[k]['cost'], 4), round(cell[k]['lo'], 4),
                           round(cell[k]['hi'], 4)] for k in sorted(ks)]}
    R['dp_optimum'] = opt

    book = {}
    for key in sorted(cell):
        c = cell[key]
        book['%d_%d_e%d' % key] = [round(c['dps'], 1), round(c['entries'], 1),
                                   round(c['useless'], 1), round(c['escapes'], 1),
                                   round(c['restarts'], 2), c['capped'], c['unsolved'],
                                   c['degen'], round(c['escapes_per_1e4_additions'], 3),
                                   round(c['useless_share_of_dps'], 5)]
    R['bookkeeping_legend'] = ('dps entries useless escapes trail_restarts capped unsolved '
                               'degenerate escapes_per_1e4_additions useless_share_of_dps')
    R['bookkeeping'] = book

    rep = []
    sec = sec_cell
    for key in sorted(sec):
        if key in cell:
            a, b = cell[key], sec[key]
            rep.append([key[0], key[1], key[2], round(a['cost'], 4), round(b['cost'], 4),
                        round(b['cost'] / a['cost'], 4),
                        int(not (b['hi'] < a['lo'] or a['hi'] < b['lo']))])
    R['replication_legend'] = 'bits DB emode cost_j0 cost_general ratio intervals_overlap'
    R['replication_table'] = rep
    R['replication_cells'] = len(rep)
    R['replication_overlapping'] = sum(t[-1] for t in rep)

    R['constants'] = {'A': A, 'J': JTAB, 'walkers': WALKERS, 'trail_cap_multiplier': CAPM,
                      'escape_lags': ESCW, 'c_asymptotic': round(C0, 6),
                      'overall_cap_sqrt_r': 30}

    flat = {k: v for k, v in R.items() if not isinstance(v, (dict, list))}
    for name in ('arm_t1596_j0', 'arm_general_a_nonzero'):
        for k, v in (R.get(name) or {}).items():
            if not isinstance(v, (dict, list)): flat[name + '.' + k] = v
    for t in det:
        flat['det_%d_%d' % (t[0], t[1])] = t[5]
        flat['det_impliedc_%d_%d' % (t[0], t[1])] = t[10]
    for t in rnd:
        flat['rnd_%d_%d' % (t[0], t[1])] = t[5]
        flat['rnd_rsqrt_%d_%d' % (t[0], t[1])] = t[10]
        flat['rnd_rlin_%d_%d' % (t[0], t[1])] = t[11]
    for t in tbl:
        flat['pair_%d_%d' % (t[0], t[1])] = t[4]
    for t in R['across_db_deterministic']:
        flat['acrossdb_det_%d' % t[0]] = t[4]
    for t in R['across_db_random']:
        flat['acrossdb_rnd_%d' % t[0]] = t[4]
    for t in R['across_db_deterministic_general_curves']:
        flat['acrossdb_det_general_%d' % t[0]] = t[4]
    for t in R['across_db_random_general_curves']:
        flat['acrossdb_rnd_general_%d' % t[0]] = t[4]
    for k, v in R['dp_optimum'].items():
        flat['optDB_' + k] = v['best_DB']; flat['optcost_' + k] = v['best_cost']

    sys.stdout.write(json.dumps(R, indent=1, sort_keys=True) + '\n')
    sys.stdout.write('ECDLP_RESULT_JSON: ' + json.dumps(flat, sort_keys=True) + '\n')

main()

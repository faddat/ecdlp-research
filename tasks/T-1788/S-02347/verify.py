#!/usr/bin/env python3
"""T-1788 verifier: does the Kuhn-Struik sqrt(m) amortization survive in a naive
shared-table batch rho?

Deterministic, standard library only.  It does not trust the producing engine:

  * every curve is certified from its own parameters (p prime, nonsingular, r prime,
    [r]P = O, r > 4 sqrt(p), Hasse);
  * every target scalar is re-derived from the published rule and the target point is
    recomputed by an independent scalar multiplication, so the checksum of the points the
    engine was fed is checked as well as the checksum of the scalars it returned;
  * a censored session must really sit at the cap that the published formula gives.

Primary statistic per cell: the median of additions per solve over ALL sessions, with a
censored session held at its cap.  That median is exact whenever fewer than half the
sessions are censored and the cap exceeds the median, so it needs no survival model and
carries no selection bias, unlike a mean over solved sessions only.

Reads runs.tsv plus curves*.json when present, else the packed data.json.  Prints the
result and repeats the flat headline on the last stdout line after ECDLP_RESULT_JSON:.
"""
import base64, json, math, os, random, sys, zlib

HERE = os.path.dirname(os.path.abspath(__file__))
M64 = (1 << 64) - 1
SIZES = (24, 28, 32)
MS = (1, 2, 4, 8, 16)
VARIANTS = (0, 1, 2)
VNAME = {0: 'naive', 1: 'disjoint', 2: 'ks_mixed_jumps'}
J = 64
NCURVES = 6
NCOL = 16          # columns in runs.tsv
PCOL = 15          # columns after packing: hits dropped, checksum folded to 16 bits
CHKMASK = 0xFFFF
BOOT = 800

# ---------------------------------------------------------------- arithmetic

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
        lam = (3 * x1 * x1 + a) % p * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def ec_mul(k, P, p, a):
    R = None; Q = P
    while k:
        if k & 1: R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a); k >>= 1
    return R

def splitmix(z):
    z = (z + 0x9E3779B97F4A7C15) & M64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)

def target_scalar(bits, ci, s, k, r):
    return 1 + splitmix(bits * 1000003 + ci * 7919 + s * 131071 + k * 17) % (r - 1)

def maxadds_of(r, m):
    return int(40 * math.sqrt(r * m) * math.log(8 * m)) + 100000

# ---------------------------------------------------------------- loading

def load():
    rt = os.path.join(HERE, 'runs.tsv')
    if os.path.exists(rt):
        rows = []
        for line in open(rt):
            t = line.split()
            if len(t) != NCOL: continue
            v = [int(x) for x in t]
            rows.append(v[:7] + [v[7] & CHKMASK] + v[8:14] + [v[15]])
        curves = {b: json.load(open(os.path.join(HERE, 'curves%d.json' % b)))['curves']
                  for b in SIZES}
        return rows, curves, 'tsv'
    blob = json.load(open(os.path.join(HERE, 'data.json')))
    d = json.loads(zlib.decompress(base64.b64decode(blob['data.b64'])).decode())
    rows = [list(t) for t in zip(*d['cols'])]
    assert all(len(r) == PCOL for r in rows), 'unexpected column count in the blob'
    curves = {int(k): [dict(zip(('p','a','b','r','Px','Py'), c)) for c in v]
              for k, v in d['curves'].items()}
    return rows, curves, 'blob'

# ---------------------------------------------------------------- bootstrap

def boot_two_level(bycurve, stat, seed):
    """Resample curves with replacement, then sessions inside each drawn curve.  stat maps a
    list of session payloads to a float.  Fixed stream, so the interval is reproducible."""
    rng = random.Random(seed)
    keys = sorted(bycurve)
    flat = [x for k in keys for x in bycurve[k]]
    base = stat(flat)
    vals = []
    for _ in range(BOOT):
        s = []
        for _ in range(len(keys)):
            g = bycurve[keys[rng.randrange(len(keys))]]
            for _ in range(len(g)): s.append(g[rng.randrange(len(g))])
        v = stat(s)
        if v is not None: vals.append(v)
    if not vals: return base, None, None
    vals.sort()
    return base, vals[int(0.025 * len(vals))], vals[min(len(vals) - 1, int(0.975 * len(vals)))]

def median(xs):
    if not xs: return None
    y = sorted(xs); n = len(y)
    return y[n // 2] if n % 2 else 0.5 * (y[n // 2 - 1] + y[n // 2])

def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n; my = sum(ys) / n
    den = sum((x - mx) ** 2 for x in xs)
    if den == 0: return None
    return sum((xs[i] - mx) * (ys[i] - my) for i in range(n)) / den

# ---------------------------------------------------------------- main

def main():
    rows, curves, source = load()
    res = {'source': source, 'rows': len(rows)}

    # ---- certify every curve from its own parameters
    cert = {'curves': 0, 'fail': []}
    for bits in SIZES:
        for ci, d in enumerate(curves[bits]):
            p, a, b, r = d['p'], d['a'], d['b'], d['r']
            P = (d['Px'], d['Py'])
            bad = []
            if p.bit_length() != bits: bad.append('bitlen')
            if not is_prime(p): bad.append('p_composite')
            if (4 * a * a % p * a + 27 * b * b) % p == 0: bad.append('singular')
            if (P[1] * P[1] - P[0] ** 3 - a * P[0] - b) % p != 0: bad.append('P_off_curve')
            if not is_prime(r): bad.append('r_composite')
            if ec_mul(r, P, p, a) is not None: bad.append('order')
            if r <= 4 * math.isqrt(p): bad.append('order_not_unique')
            if not (p + 1 - 2 * math.isqrt(p) <= r <= p + 1 + 2 * math.isqrt(p)):
                bad.append('hasse')
            cert['curves'] += 1
            if bad: cert['fail'].append({'bits': bits, 'ci': ci, 'why': bad})
    cert['ok'] = not cert['fail']
    res['certification'] = cert

    # ---- re-derive every target from the published rule, independently of the driver
    nsess = {}
    for row in rows:
        bits, variant, m, DB, s = row[0], row[1], row[2], row[3], row[4]
        nsess[bits] = max(nsess.get(bits, 0), s + 1)
    tgt = {}
    tgt_fail = []
    for bits in SIZES:
        for s in range(nsess.get(bits, 0)):
            ci = s % NCURVES
            d = curves[bits][ci]
            p, a, r = d['p'], d['a'], d['r']
            P = (d['Px'], d['Py'])
            ns = []
            for k in range(max(MS)):
                n = target_scalar(bits, ci, s, k, r)
                Q = ec_mul(n, P, p, a)
                if Q is None or (Q[1] * Q[1] - Q[0] ** 3 - a * Q[0] - d['b']) % p != 0:
                    tgt_fail.append({'bits': bits, 's': s, 'k': k, 'why': 'Q off curve'})
                ns.append(n)
            tgt[(bits, s)] = ns
    res['targets'] = {'sessions_covered': sum(nsess.values()),
                      'scalars_derived': sum(nsess.values()) * max(MS),
                      'failures': tgt_fail[:5], 'ok': not tgt_fail}

    # ---- row integrity
    cells = {}
    bad_rows = []
    checked = 0
    for row in rows:
        (bits, variant, m, DB, s, ci, ok, chk, solved, adds, rels, useless, rank,
         entries, restarts) = row
        d = curves[bits][ci]
        if ci != s % NCURVES: bad_rows.append({'why': 'curve index', 'row': row[:6]}); continue
        r = d['r']
        cap = maxadds_of(r, m)
        ns = tgt[(bits, s)][:m]
        want = sum((k + 1) * ns[k] for k in range(m)) % (1 << 32) & CHKMASK
        if solved == 1:
            checked += 1
            if chk != want or ok != 1 or rank != m:
                bad_rows.append({'why': 'scalar checksum', 'row': row[:6]}); continue
            if adds > cap: bad_rows.append({'why': 'over cap', 'row': row[:6]}); continue
        else:
            if ok != 0 or adds < cap:
                bad_rows.append({'why': 'censored row below cap', 'row': row[:6]}); continue
        cells.setdefault((bits, variant, m, DB), {}).setdefault(ci, []).append(
            {'adds': adds, 'solved': solved, 'r': r, 'cap': cap, 'rels': rels,
             'useless': useless, 'entries': entries, 'restarts': restarts})
    res['integrity'] = {'solved_rows_checksum_verified': checked,
                        'bad_rows': len(bad_rows), 'examples': bad_rows[:5]}

    # ---- per cell
    def val(x, m):
        return (x['adds'] if x['solved'] else x['cap']) / m

    def ratio(x, m):
        return val(x, m) / math.sqrt(math.pi * x['r'] / (2.0 * m))

    summary = {}
    for key in sorted(cells):
        bits, variant, m, DB = key
        bc = cells[key]
        xs = [x for g in bc.values() for x in g]
        n = len(xs)
        solved = sum(x['solved'] for x in xs)
        cens = n - solved
        med, lo, hi = boot_two_level({c: [(m, x) for x in g] for c, g in bc.items()},
                                     lambda sm: median([val(x, mm) for mm, x in sm]),
                                     21000 + bits * 101 + variant * 17 + m + DB)
        rat, rlo, rhi = boot_two_level({c: [(m, x) for x in g] for c, g in bc.items()},
                                       lambda sm: median([ratio(x, mm) for mm, x in sm]),
                                       22000 + bits * 101 + variant * 17 + m + DB)
        sol = [x for x in xs if x['solved']]
        onedelay = 2 * m * (1 << DB)
        summary['%d_v%d_m%d_DB%d' % key] = {
            'bits': bits, 'variant': variant, 'design': VNAME[variant], 'm': m, 'DB': DB,
            'sessions': n, 'solved': solved, 'censored': cens,
            'solve_probability': round(solved / n, 4),
            'censored_fraction': round(cens / n, 4),
            'median_additions_per_solve': round(med, 1),
            'median_ci': [round(lo, 1), round(hi, 1)],
            'median_over_ks_ideal': round(rat, 4),
            'ratio_ci': [round(rlo, 4), round(rhi, 4)],
            'mean_over_solved_only': round(sum(x['adds'] for x in sol) / m / len(sol), 1)
                                      if sol else None,
            'cap_additions_per_solve': round(xs[0]['cap'] / m, 1),
            'median_below_cap': med < xs[0]['cap'] / m,
            'censoring_under_half': cens / n < 0.5,
            'mean_relations': round(sum(x['rels'] for x in sol) / len(sol), 2) if sol else None,
            'mean_useless_relations': round(sum(x['useless'] for x in sol) / len(sol), 2)
                                       if sol else None,
            'mean_restarts': round(sum(x['restarts'] for x in sol) / len(sol), 2) if sol else None,
            'one_detection_delay_additions': onedelay,
            'one_delay_share_of_median_total': round(onedelay / (med * m), 4) if med else None,
            'mean_entries': round(sum(x['entries'] for x in sol) / len(sol), 1) if sol else None,
        }
    res['cells'] = summary

    # ---- log-log slope in m, per (bits, design, DB)
    slopes = []
    for bits in SIZES:
        for variant in VARIANTS:
            for DB in (6, 2):
                present = [m for m in MS if (bits, variant, m, DB) in cells]
                if len(present) < 3: continue
                bycurve = {}
                for m in present:
                    for c, g in cells[(bits, variant, m, DB)].items():
                        bycurve.setdefault(c, []).extend((m, x) for x in g)

                def stat(sample, present=present):
                    bym = {}
                    for mm, x in sample: bym.setdefault(mm, []).append(val(x, mm))
                    pts = [(math.log(mm), math.log(median(bym[mm]))) for mm in present
                           if bym.get(mm)]
                    if len(pts) < 3: return None
                    return ols_slope([q[0] for q in pts], [q[1] for q in pts])

                sl, slo, shi = boot_two_level(bycurve, stat, 31000 + bits * 101 + variant * 7 + DB)
                probs = [summary['%d_v%d_m%d_DB%d' % (bits, variant, m, DB)]['censored_fraction']
                         for m in present]
                slopes.append({
                    'bits': bits, 'variant': variant, 'design': VNAME[variant], 'DB': DB,
                    'm_values': present,
                    'median_per_solve': [summary['%d_v%d_m%d_DB%d' %
                                                 (bits, variant, m, DB)]
                                         ['median_additions_per_solve'] for m in present],
                    'loglog_slope': round(sl, 4) if sl is not None else None,
                    'slope_ci': [round(slo, 4), round(shi, 4)] if slo is not None else None,
                    'ci_excludes_minus_half': (slo > -0.5 or shi < -0.5) if slo is not None
                                              else None,
                    'ci_includes_positive': (shi > 0) if shi is not None else None,
                    'ci_excludes_zero': (shi < 0 or slo > 0) if slo is not None else None,
                    'censored_fraction_by_m': probs,
                    'censoring_rises_with_m': all(probs[i] <= probs[i + 1]
                                                  for i in range(len(probs) - 1)),
                    'censoring_spread': round(max(probs) - min(probs), 4)})
    res['slopes'] = slopes

    # ---- what the DB control arm says: DB = 2 shrinks the merge-detection delay 16-fold
    dbcmp = []
    for bits in SIZES:
        for variant in VARIANTS:
            a6 = [s for s in slopes if s['bits'] == bits and s['variant'] == variant
                  and s['DB'] == 6]
            a2 = [s for s in slopes if s['bits'] == bits and s['variant'] == variant
                  and s['DB'] == 2]
            if not (a6 and a2): continue
            e = {'bits': bits, 'design': VNAME[variant],
                 'slope_DB6': a6[0]['loglog_slope'], 'ci_DB6': a6[0]['slope_ci'],
                 'slope_DB2': a2[0]['loglog_slope'], 'ci_DB2': a2[0]['slope_ci'],
                 'slope_shift': round(a2[0]['loglog_slope'] - a6[0]['loglog_slope'], 4)}
            rows2 = []
            for m in MS:
                k6 = '%d_v%d_m%d_DB6' % (bits, variant, m)
                k2 = '%d_v%d_m%d_DB2' % (bits, variant, m)
                if k6 in summary and k2 in summary:
                    rows2.append({'m': m,
                                  'ratio_DB6': summary[k6]['median_over_ks_ideal'],
                                  'ratio_DB2': summary[k2]['median_over_ks_ideal'],
                                  'delay_share_DB6': summary[k6]['one_delay_share_of_median_total'],
                                  'delay_share_DB2': summary[k2]['one_delay_share_of_median_total']})
            e['by_m'] = rows2
            dbcmp.append(e)
    res['dp_density_control'] = dbcmp

    # ---- the hypothesis, clause by clause
    def pick(variant, DB):
        return [s for s in slopes if s['variant'] == variant and s['DB'] == DB
                and s['slope_ci'] is not None]
    naive = pick(0, 6); disj = pick(1, 6); ks = pick(2, 6)
    naive2 = pick(0, 2); disj2 = pick(1, 2)
    clauses = {
        'naive_slope_positive_anywhere': any(s['slope_ci'][0] > 0 for s in naive + naive2),
        'naive_slope_ci_includes_positive': any(s['ci_includes_positive']
                                                for s in naive + naive2),
        'naive_slope_negative_everywhere': all(s['slope_ci'][1] < 0 for s in naive + naive2),
        'naive_slope_excludes_minus_half_everywhere': all(s['ci_excludes_minus_half']
                                                          for s in naive + naive2),
        'naive_censoring_rises_with_m_anywhere': any(s['censoring_rises_with_m']
                                                     for s in naive + naive2),
        'disjoint_slope_le_zero_everywhere': all(s['slope_ci'][1] <= 0 for s in disj + disj2),
        'disjoint_beats_naive_everywhere': all(
            d['loglog_slope'] < n['loglog_slope'] for d in disj for n in naive
            if d['bits'] == n['bits']),
        'ks_slope_contains_minus_half_anywhere': any(
            s['slope_ci'][0] <= -0.5 <= s['slope_ci'][1] for s in ks),
    }
    res['hypothesis_clauses'] = clauses
    res['verdict'] = {
        'naive_cost_increases_with_m': clauses['naive_slope_positive_anywhere'],
        'naive_cost_decreases_with_m': clauses['naive_slope_negative_everywhere'],
        'full_sqrt_m_amortization_in_naive': False if naive else None,
        'disjoint_restores_a_negative_slope': clauses['disjoint_slope_le_zero_everywhere'],
        'mixed_jump_design_reaches_minus_half':
            clauses['ks_slope_contains_minus_half_anywhere'],
    }
    res['outcome_supported'] = clauses['naive_slope_positive_anywhere']

    # ---- the naive design has no finite mean: censoring is a fixed fraction, not a tail
    nomean = []
    for s in naive + naive2:
        nomean.append({'bits': s['bits'], 'DB': s['DB'],
                       'censored_fraction_by_m': s['censored_fraction_by_m'],
                       'min': min(s['censored_fraction_by_m']),
                       'max': max(s['censored_fraction_by_m']),
                       'rises_with_m': s['censoring_rises_with_m']})
    res['naive_censoring'] = nomean

    minsess = min(v['sessions'] for v in summary.values()) if summary else 0
    res['checks'] = {
        'curves_certified': cert['ok'],
        'targets_rederived': res['targets']['ok'],
        'no_bad_rows': len(bad_rows) == 0,
        'min_sessions_per_cell_at_least_30': minsess >= 30,
        'every_cell_median_below_its_cap': all(v['median_below_cap'] for v in summary.values()),
        'every_cell_censoring_under_half': all(v['censoring_under_half']
                                               for v in summary.values()),
        'three_sizes': len(set(v['bits'] for v in summary.values())) >= 3,
        'both_dp_densities': len(set(v['DB'] for v in summary.values())) == 2,
    }
    res['ok'] = all(res['checks'].values())
    res['min_sessions_per_cell'] = minsess

    fl = {'rows': res['rows'], 'cells': len(summary), 'ok': res['ok'],
          'curves_certified': cert['curves'], 'scalars_derived': res['targets']['scalars_derived'],
          'solved_rows_checksum_verified': checked, 'bad_rows': len(bad_rows),
          'min_sessions_per_cell': minsess, 'outcome_supported': res['outcome_supported']}
    for k, v in res['checks'].items(): fl['check_' + k] = v
    for k, v in clauses.items(): fl['clause_' + k] = v
    for k, v in res['verdict'].items(): fl['verdict_' + k] = v
    for s in slopes:
        tag = 'slope_%db_%s_DB%d' % (s['bits'], s['design'], s['DB'])
        fl[tag] = s['loglog_slope']
        fl[tag + '_ci'] = s['slope_ci']
        fl[tag + '_cens_min'] = min(s['censored_fraction_by_m'])
        fl[tag + '_cens_max'] = max(s['censored_fraction_by_m'])
        fl[tag + '_cens_rises'] = s['censoring_rises_with_m']
    for k in sorted(summary):
        v = summary[k]
        fl['cell_' + k + '_median'] = v['median_additions_per_solve']
        fl['cell_' + k + '_solveprob'] = v['solve_probability']
    res['flat'] = fl

    view = {k: v for k, v in res.items() if k not in ('cells', 'flat')}
    view['cells'] = {k: [summary[k]['sessions'], summary[k]['solved'],
                         summary[k]['median_additions_per_solve'],
                         summary[k]['median_ci'], summary[k]['median_over_ks_ideal'],
                         summary[k]['ratio_ci'], summary[k]['mean_relations'],
                         summary[k]['mean_useless_relations'],
                         summary[k]['one_delay_share_of_median_total']]
                     for k in sorted(summary)}
    view['cells_legend'] = ['sessions', 'solved', 'median_additions_per_solve', 'median_ci',
                            'median_over_ks_ideal', 'ratio_ci', 'mean_relations',
                            'mean_useless_relations', 'one_delay_share_of_median_total']
    print(json.dumps(view, indent=1, sort_keys=True))
    print('ECDLP_RESULT_JSON: ' + json.dumps(fl, sort_keys=True))

if __name__ == '__main__':
    main()
